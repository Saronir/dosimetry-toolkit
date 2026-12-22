"""Read a full-resolution reconstruction with its original RP and per-beam provenance."""
from __future__ import annotations
import json
from pathlib import Path

import numpy as np
import pydicom

from compare_plan_log import checked
from coordinate_transform import KINDS, circular_delta, device_keys
from parse_rtplan import indexed, read_beam, validate_plan
from reconstruct_rtplan import digest, load_npz


def read_inputs(plan_path, root):
    root = Path(root)
    summary = json.loads((root / "full_reconstruction_summary.json").read_text())
    if (summary["schema"] != "dosimetry.full_plan_reconstruction.v1"
            or summary["clinical_use"] is not False):
        raise ValueError("Expected a full research reconstruction summary")
    if digest(plan_path) != summary["input_sha256"]["source_plan"]:
        raise ValueError("Original source plan bytes differ from reconstruction summary")
    source = pydicom.dcmread(plan_path, stop_before_pixels=True)
    fg = int(summary["fraction_group_number"])
    _, groups = validate_plan(source)
    order = list(indexed(groups[fg].ReferencedBeamSequence, "ReferencedBeamNumber"))
    if (order != summary["beam_order"] or set(map(str, order)) != set(summary["beams"])
            or len(order) != summary["beam_count"]):
        raise ValueError("Source and reconstruction beam sets or order differ")
    return source, summary, fg, order


def read_mapped_beam(source, summary, root, n):
    fg = summary["fraction_group_number"]
    plan, pm = read_beam(source, n, fg)
    record = summary["beams"][str(n)]
    path = Path(root) / f"beam_{n:04d}" / "mapped_trajectory.npz"
    fingerprint = digest(path)
    saved = record.get("mapped_trajectory_sha256")
    if (saved is not None or summary.get("mapped_hashes_required")) and saved != fingerprint:
        raise ValueError(f"Beam {n}: mapped trajectory SHA-256 mismatch")
    data = load_npz(path)
    count = record["source_snapshot_count"]
    if (record["beam_number"] != n or record["fraction_group_number"] != fg
            or count < 3 or not np.array_equal(data["snapshot"], np.arange(count))
            or not np.array_equal(data["leaf_ids"], np.arange(1, 121))
            or not np.array_equal(data["device_MLCX_boundaries_mm"], plan["device_MLCX_boundaries_mm"])):
        raise ValueError(f"Beam {n}: identity, sample count or MLC model mismatch")
    times = checked(data, "time_s", (count,))
    if times[0] < 0 or np.any(np.diff(times) <= 0):
        raise ValueError(f"Beam {n}: invalid nominal time")
    keys = device_keys(plan)
    for kind in KINDS:
        mu = checked(data, "cumulative_mu_" + kind, (count,))
        hold = checked(data, "beam_hold_" + kind, (count,)) != 0
        checked(data, "control_point_" + kind, (count,))
        stats = record["mu"][kind]
        dm = np.diff(mu)
        if (mu[0] != 0 or mu[-1] <= 0 or np.any(dm < 0)
                or abs(mu[-1] - stats["total"]) > 1e-8
                or np.count_nonzero(dm == 0) != stats["zero_intervals"]
                or abs(dm[hold[:-1] | hold[1:]].sum() - stats["positive_mu_touching_nonzero_hold"]) > 1e-8):
            raise ValueError(f"Beam {n}: {kind} MU or hold accounting differs from summary")
        for axis in ("gantry_deg", "collimator_deg", "couch_rotation_deg"):
            v = checked(data, axis + "_" + kind, (count,))
            raw = checked(data, axis + "_candidate_" + kind, (count,))
            if axis == "gantry_deg":
                if not np.array_equal(v, raw) or np.any(np.isclose(
                        np.abs(circular_delta(v[1:], v[:-1])), 180, rtol=0, atol=1e-7)):
                    raise ValueError(f"Beam {n}: inconsistent or ambiguous gantry")
            else:
                limit = summary["profile"]["diagnostic_guards"]["max_static_angle_difference_deg"]
                if (not np.isfinite(plan[axis]).all()
                        or np.max(np.abs(circular_delta(v, plan[axis][0]))) > 1e-8
                        or np.max(np.abs(circular_delta(raw, v))) > limit):
                    raise ValueError(f"Beam {n}: {axis} static template mismatch")
        for axis, key in keys.items():
            v = checked(data, key + "_" + kind, (count, 120 if axis == "MLCX" else 2))
            if axis != "MLCX" and np.any(v[:, 1] < v[:, 0]):
                raise ValueError(f"Beam {n}: crossed {axis} jaws")
    return plan, pm, data, fingerprint
