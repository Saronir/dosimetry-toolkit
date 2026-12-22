#!/usr/bin/env python3
"""Build a local, research-only playback session from a matched RP and trajectory data."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import shutil
import tempfile
import xml.etree.ElementTree as ET

import numpy as np
import pydicom

from coordinate_transform import KINDS, circular_delta, device_keys, prepare, read_profile
from mapped_input import read_inputs, read_mapped_beam
from parse_rtplan import read_beam
from reconstruct_full_plan import prepare_full, read_manifest
from reconstruct_rtplan import digest, read_trajectory, source_gantry_sense

PROFILE = Path(__file__).resolve().parent / "profiles/scale3_v5_hd120_joint_experimental.json"
SCHEMA = "dosimetry.viewer.v1"
HEADER = ["time_s", "mu", "gantry_deg", "collimator_deg", "couch_deg",
          "x1_mm", "x2_mm", "y1_mm", "y2_mm", "beam_on"]
HEADER += [f"{bank}{i}" for bank in "ab" for i in range(60)]


def unwrapped(degrees):
    a = np.asarray(degrees, dtype=float)
    d = circular_delta(a[1:], a[:-1])
    if np.any(np.isclose(np.abs(d), 180., atol=1e-7, rtol=0)):
        raise ValueError("Ambiguous 180 degree rotation in playback")
    return np.r_[a[0] % 360, a[0] % 360 + np.cumsum(d)]


def log_frames(plan, data, kind):
    """Use mapped *candidate* angles here. Static RP values are stored separately."""
    keys = device_keys(plan)
    mu = data["cumulative_mu_" + kind]
    angles = [unwrapped(data[name + "_candidate_" + kind]) for name in
              ("gantry_deg", "collimator_deg", "couch_rotation_deg")]
    return np.column_stack([data["time_s"], mu, *angles, data[keys["X"] + "_" + kind],
                            data[keys["Y"] + "_" + kind], np.r_[np.diff(mu) > 0, False],
                            data[keys["MLCX"] + "_" + kind], data["control_point_" + kind],
                            data["beam_hold_" + kind]])


def plan_frames(plan, data):
    """Illustrative reference on the expected stream's normalized MU axis, never log CP labels."""
    p = plan["normalized_meterset"]
    if p[0] != 0 or p[-1] != 1 or np.any(np.diff(p) <= 0):
        return None
    try:
        source_gantry_sense(plan)
    except ValueError:
        return None
    mu = data["cumulative_mu_expected"]
    u = mu / mu[-1]
    keys = device_keys(plan)
    cols = np.column_stack([unwrapped(plan["gantry_deg"]), plan["collimator_deg"],
                            plan["couch_rotation_deg"], plan[keys["X"]], plan[keys["Y"]],
                            plan[keys["MLCX"]]])
    coords = np.column_stack([np.interp(u, p, col) for col in cols.T])
    return np.column_stack([data["time_s"], u * plan["cumulative_mu"][-1], coords[:, :7],
                            np.r_[np.diff(u) > 0, False], coords[:, 7:]])


def write_frames(path, frames, mapped):
    if (not np.isfinite(frames).all() or np.any(np.diff(frames[:, 0]) <= 0)
            or np.any(np.diff(frames[:, 1]) < 0) or frames[0, 0] < 0):
        raise ValueError("Invalid playback data, time or MU sequence")
    if (np.max(np.abs(frames[:, 5:9])) > 220 or np.max(np.abs(frames[:, 10:130])) > 200
            or np.any(frames[:, 5] > frames[:, 6]) or np.any(frames[:, 7] > frames[:, 8])):
        raise ValueError("Coordinates outside schematic playback bounds or crossed jaws")
    header = HEADER + (["log_cp", "hold_code"] if mapped else [])
    if frames.shape[1] != len(header):
        raise ValueError("Expected 60 leaf pairs")
    with path.open("x", encoding="ascii", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        for row in frames.tolist():
            row[9] = int(row[9])
            w.writerow(row)
    gap = frames[:, 70:130] - frames[:, 10:70]
    return {"sha256": digest(path), "negative_gaps": int(np.sum(gap < 0)), "min_gap_mm": float(gap.min())}


def write_beam(root, n, plan, pm, data):
    edges = data["device_MLCX_boundaries_mm"]
    if len(edges) != 61 or not np.allclose(np.diff(edges), [5]*14 + [2.5]*32 + [5]*14, rtol=0, atol=1e-6):
        raise ValueError(f"Beam {n}: expected HD120 MLCX boundaries")
    sad = pm["source_axis_distance_mm"]
    if sad is None or sad <= 540:
        raise ValueError(f"Beam {n}: invalid SAD for schematic head")
    bd = root / f"beam_{n:04d}"
    bd.mkdir()
    machine = ET.Element("machine", sad=str(sad), jaw_distance="360", mlc_distance="510",
                         jaw_thickness="65", leaf_thickness="60", leaf_travel="200", jaw_travel="220")
    ET.SubElement(machine, "leaves", edges=" ".join(map(str, edges.tolist())))
    ET.ElementTree(machine).write(bd / "machine.xml", encoding="utf-8", xml_declaration=True)
    row = {"number": n, "snapshots": len(data["snapshot"]), "plan_cps": pm["control_point_count"],
           "machine_sha256": digest(bd / "machine.xml"),
           "static_collimator_deg": float(plan["collimator_deg"][0] % 360),
           "static_couch_deg": float(plan["couch_rotation_deg"][0] % 360)}
    for kind in KINDS:
        row[kind] = write_frames(bd / (kind + ".csv"), log_frames(plan, data, kind), True)
    ref = plan_frames(plan, data)
    if ref is not None and np.all(ref[:, 10:70] <= ref[:, 70:130]):
        row["plan"] = write_frames(bd / "plan.csv", ref, False)
    return row


def build_session(args, root):
    profile = read_profile(PROFILE)
    rows = []
    legacy = False
    if args.mapped_dir:
        source, summary, fg, order = read_inputs(args.plan, args.mapped_dir)
        for key in ("mappings", "log_version", "axis_scale_code", "mlc_model_code", "name"):
            if summary["profile"].get(key) != profile[key]:
                raise ValueError("Existing reconstruction does not use the joint v5 scale 3 HD120 profile")
        for n in order:
            plan, pm, data, _ = read_mapped_beam(source, summary, args.mapped_dir, n)
            legacy |= "mapped_trajectory_sha256" not in summary["beams"][str(n)]
            rows.append(write_beam(root, n, plan, pm, data))
    else:
        source = pydicom.dcmread(args.plan, stop_before_pixels=True)
        if args.manifest:
            fg, paths = read_manifest(args.manifest, args.path_root)
            order, plans, metas, maps, *_ = prepare_full(source, fg, paths, profile)
            rows = [write_beam(root, n, plans[n], metas[n], maps[n]) for n in order]
        else:
            fg, n = args.fraction_group, args.beam_number
            plan, pm = read_beam(source, n, fg)
            log, lm = read_trajectory(args.trajectory)
            mapped, _ = prepare(plan, pm, log, lm, profile)
            rows.append(write_beam(root, n, plan, pm, mapped))
    session = dict(schema=SCHEMA, profile=profile["name"], coordinate_mapping_verified=False,
                   clinical_use=False, fraction_group=fg, legacy_maps_without_hashes=legacy, beams=rows,
                   timing="Native nominal seconds. Positive MU refers to the following interval.",
                   plan_reference="Linear interpolation at normalized log-expected MU when unambiguous.",
                   angles="Continuous mapped log angles. RP mode uses static original collimator and couch.")
    (root / "session.json").write_text(json.dumps(session, indent=2, allow_nan=False) + "\n")
    return session


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True, type=Path, help="Original source RTPLAN")
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--mapped-dir", type=Path, help="Full reconstruction directory, including a preview")
    src.add_argument("--manifest", type=Path, help="Full-plan manifest for original parser exports")
    src.add_argument("--trajectory", type=Path, help="One trajectory.npz (+ summary.json) or VOSTL .bin")
    parser.add_argument("--path-root", type=Path, default=Path.cwd())
    parser.add_argument("--beam-number", type=int)
    parser.add_argument("--fraction-group", type=int)
    parser.add_argument("--accept-experimental-mapping", action="store_true", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.trajectory and (not args.beam_number or not args.fraction_group):
        parser.error("--trajectory requires --beam-number and --fraction-group")
    if not args.trajectory and (args.beam_number is not None or args.fraction_group is not None):
        parser.error("Beam and fraction selectors apply only to --trajectory")
    out = args.out.expanduser().absolute()
    stage = None
    try:
        if out.exists():
            raise FileExistsError(f"Output already exists: {out}")
        out.parent.mkdir(parents=True, exist_ok=True)
        stage = Path(tempfile.mkdtemp(prefix=".viewer-", dir=out.parent))
        session = build_session(args, stage)
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
        stage = None
        if session["legacy_maps_without_hashes"]:
            print("Warning: these legacy maps lack saved hashes. Only consistency checks are available.")
        for b in session["beams"]:
            print(f"Beam {b['number']} | {b['snapshots']} snapshots | "
                  f"{b['actual']['negative_gaps']} negative recorded gaps | plan overlay {'yes' if 'plan' in b else 'unavailable'}")
        print("Research playback session:", out / "session.json")
    except (OSError, ImportError, ValueError, KeyError, TypeError, IndexError, AttributeError,
            pydicom.errors.InvalidDicomError) as exc:
        parser.exit(1, f"Viewer export failed: {exc}\n")
    finally:
        if stage is not None:
            shutil.rmtree(stage, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
