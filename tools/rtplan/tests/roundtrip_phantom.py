"""Make a local synthetic four-beam demo and exercise both offline RP paths."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from test_full_plan import multi_fixture, PROFILE
from reconstruct_full_plan import main as full
from reconstruct_tps_proxy import main as proxy
from reconstruct_rtplan import save_research_dicom, load_npz
from check_reconstruction import check


def make_source(root, size_matched=False):
    counts = [5651, 2850, 2874, 2998] if size_matched else [601, 451, 451, 451]
    cps = [178, 98, 98, 98] if size_matched else [41, 31, 31, 31]
    ds, paths, source, manifest = multi_fixture(root, counts, cps, modulated=True)
    ds.StudyID = "TEST"
    ds.StudyDate = "20260101"
    ds.StudyTime = "120000"
    # Exercise both directions across zero. Preserve the shared time and MU grid.
    for beam in ds.BeamSequence:
        n = int(beam.BeamNumber)
        path = paths[n]
        data = load_npz(path)
        if n in (2, 3):
            for cp in beam.ControlPointSequence:
                cp.GantryAngle = format((-float(cp.GantryAngle)) % 360, ".12g")
                if cp.GantryRotationDirection == "CW":
                    cp.GantryRotationDirection = "CC"
            for kind in ("actual", "expected"):
                key = "gantry_deg_" + kind
                data[key] = (-data[key]) % 360
        data["collimator_deg_actual"] = data["collimator_deg_actual"].astype(float) - 0.012
        data["couch_rotation_deg_actual"] = data["couch_rotation_deg_actual"].astype(float) + 0.035
        # Close a peripheral pair throughout, then introduce a tiny recorded overlap.
        for cp in beam.ControlPointSequence:
            leaves = cp.BeamLimitingDevicePositionSequence[2].LeafJawPositions
            leaves[0] = leaves[60] = 0.
        for kind in ("actual", "expected"):
            data["mlc_" + kind + "_mm"][:, [0, 60]] = 0.
        data["mlc_actual_mm"][100, 60] = -data["mlc_actual_mm"][100, 0] - 0.003
        np.savez_compressed(path, **data)
    save_research_dicom(ds, source)
    return source, manifest


def run(root, size_matched=False, write=False):
    root = root.expanduser().absolute()
    root.mkdir(parents=True, exist_ok=False)
    source, manifest = make_source(root, size_matched)
    raw = root / "full"
    base = ["--plan", str(source), "--accept-experimental-mapping"]
    full(base + ["--manifest", str(manifest), "--mapping", str(PROFILE), "--out", str(raw)]
         + (["--write-dicom", "--confirm-phantom"] if write else []))
    if write:
        results = {"synthetic": True, "checks": {}}
        for kind in ("expected", "actual"):
            dest = root / ("proxy_" + kind)
            proxy(base + ["--mapped-dir", str(raw), "--kind", kind, "--out", str(dest),
                          "--write-dicom", "--confirm-isolated-phantom-research"])
            for is_proxy, rp in [(False, raw / f"RP_RESEARCH_FULL_{kind}.dcm"),
                                 (True, dest / f"RP_RESEARCH_TPS_PROXY_{kind}.dcm")]:
                result = check(source, raw, rp, kind, is_proxy)
                results["checks"][rp.name] = result
                print("Readback OK", rp.name, result["total_control_points"], "control points", flush=True)
        (root / "checks.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--size-matched", action="store_true")
    p.add_argument("--write-synthetic", action="store_true", help="Also write and check synthetic plans")
    a = p.parse_args()
    run(a.out, a.size_matched, a.write_synthetic)
