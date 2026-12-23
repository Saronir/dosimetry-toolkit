"""Read a beam record, compare optional water scans and export research results."""

import csv
import json
from pathlib import Path

import numpy as np

from ..dose import read_3ddose
from ..head.transport import digest, write_json
from .a19 import chamber_deck
from .draw import draw_chamber
from .reference import keys, names, read_json, reference
from .scans import compare, read_scans, sample


def bind_grid(beam, meta, path, output):
    keys(
        meta,
        "schema machine_id beam_id mode setup provenance model_id normalization sha256",
    )
    names(meta, "model_id")
    allowed = [
        "dose_to_water_per_source_fluence",
        "dose_to_water_per_phase_space_record",
        "dose_to_water_per_primary",
    ]
    if beam["provenance"] == "synthetic":
        allowed.append("fabricated_test_values")
    if (
        meta["schema"] != "dosimetry.static_water.v1"
        or meta["normalization"] not in allowed
    ):
        raise ValueError("Require an unscaled static water dose score")
    for key in ("machine_id", "beam_id", "mode", "setup", "provenance"):
        if meta[key] != beam[key]:
            raise ValueError(f"Grid metadata mismatch for {key}")
    if digest(path) != meta["sha256"]:
        raise ValueError("Water grid SHA256 mismatch")
    g = read_3ddose(path)
    score = sample(g, 0, 0, 100)
    if score <= 0:
        raise ValueError("Reference water score must be positive")
    scale = output / score
    if not np.isfinite(scale) or not np.isfinite(g.dose.max() * scale):
        raise ValueError("Invalid scale")
    return g, {
        "metadata": meta,
        "reference_native": score,
        "Gy_per_MU_per_native_unit": scale,
        "point_method": "trilinear at voxel centres, CAX 100 mm water depth",
    }


def calibrate(record, out, scans=None, water=None, metadata=None):
    if bool(water) != bool(metadata):
        raise ValueError("Supply --water and --metadata together")
    beam = read_json(record)
    if not isinstance(beam, dict):
        raise TypeError("Expected a JSON beam record")
    curves = read_scans(scans, beam) if scans else {}
    result = reference(beam, curves)
    report = {
        "scope": "Research only. Reference liquid water, no clinical release or uncertainty budget.",
        "input": beam,
        "result": result,
        "record_sha256": digest(record),
    }
    if scans:
        report.update(
            scans_sha256=digest(scans),
            series=[
                {
                    "kind": k,
                    "field_mm": [fx, fy],
                    "depth_mm": None if k == "pdd" else depth,
                    "samples": points,
                }
                for (k, fx, fy, depth), points in curves.items()
            ],
        )
    rows = []
    if water:
        grid, info = bind_grid(beam, read_json(metadata), water, result["Gy_per_MU"])
        report["water_grid"] = info
        scale = info["Gy_per_MU_per_native_unit"]
        rows = compare(grid, curves, scale)
        report["comparison_points"] = len(rows)
    out.mkdir(parents=True, exist_ok=False)
    if water:
        np.savez_compressed(
            out / "reference_water.npz",
            x_edges_cm=grid.x,
            y_edges_cm=grid.y,
            z_edges_cm=grid.z,
            dose_water_Gy_per_MU_zyx=grid.dose * scale,
            native_relative_uncertainty_zyx=grid.rel_unc,
            provenance=beam["provenance"],
            machine_id=beam["machine_id"],
            beam_id=beam["beam_id"],
            research_only=True,
        )
    if rows:
        with (out / "comparison.csv").open("w", newline="") as dst:
            writer = csv.DictWriter(dst, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    write_json(out / "reference.json", report)
    return report


def register(sub):
    p = sub.add_parser(
        "beam-reference",
        help="Research photon calibration at 10 cm in water",
        allow_abbrev=False,
    )
    p.add_argument("record", type=Path, help="Photon beam and calibration JSON")
    p.add_argument("--scans", type=Path, help="PDD, profile and output factor CSV")
    p.add_argument("--water", type=Path, help="Optional static reference .3ddose")
    p.add_argument(
        "--metadata", type=Path, help="Matching static water grid description JSON"
    )
    p.add_argument("--out", type=Path, required=True, help="New results directory")

    def run(a):
        try:
            report = calibrate(a.record, a.out, a.scans, a.water, a.metadata)
        except (ValueError, TypeError, OSError, OverflowError) as err:
            p.error(str(err))
        print("Research only |", report["input"]["provenance"], "| 100 mm in water")
        print(json.dumps(report["result"], indent=2))

    p.set_defaults(func=run)
    q = sub.add_parser(
        "a19", help="Export an approximate A19 egs_chamber input", allow_abbrev=False
    )
    q.add_argument("--out", type=Path, required=True, help="New results directory")

    def export(a):
        deck, info = chamber_deck()
        try:
            a.out.mkdir(parents=True, exist_ok=False)
            (a.out / "a19.egsinp").write_text(deck)
            write_json(a.out / "a19.json", info)
            draw_chamber(a.out / "a19.png")
        except OSError as err:
            q.error(str(err))
        print("Synthetic cavity-dose test only |", a.out)

    q.set_defaults(func=export)
