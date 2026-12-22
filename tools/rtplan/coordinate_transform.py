#!/usr/bin/env python3
"""Experimental native log -> DICOM beam coordinate candidates (no clinical validation)."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from compare_plan_log import checked, align, interp, metrics

SCHEMA = "dosimetry.coordinate_profile.v1"
AXES = ("gantry_deg", "collimator_deg", "couch_rotation_deg")
KINDS = ("actual", "expected")
GUARDS = ("min_matched_fraction", "max_relative_mu_difference", "max_gantry_rms_deg",
          "max_jaw_rms_mm", "max_mlc_rms_mm", "max_static_angle_difference_deg",
          "max_static_translation_difference_mm")


def read_profile(path):
    p = json.loads(Path(path).read_text())
    if p.get("schema") != SCHEMA or p.get("status") != "experimental":
        raise ValueError("An explicit experimental coordinate profile is required")
    if set(p["mappings"]) != {*AXES, "X", "Y", "MLCX"}:
        raise ValueError("Profile must specify all six axis mappings")
    if set(p["static_template_axes"]) != {"collimator_deg", "couch_rotation_deg"}:
        raise ValueError("This release supports static template collimator and couch only")
    for k in AXES:
        m = p["mappings"][k]
        if m["sign"] not in (-1, 1) or m["offset_deg"] not in (0, 90, 180, 270):
            raise ValueError(f"Invalid angle transform: {k}")
    for k in ("X", "Y"):
        m = p["mappings"][k]
        if type(m["swap"]) is not bool or any(m[s] not in (-1, 1) for s in ("first_sign", "second_sign")):
            raise ValueError(f"Invalid jaw transform: {k}")
    m = p["mappings"]["MLCX"]
    if sorted([m["dicom_bank1_log_bank"], m["dicom_bank2_log_bank"]]) != [1, 2]:
        raise ValueError("Invalid MLC bank permutation")
    if type(m["reverse_pairs_in_both_banks"]) is not bool or any(m[s] not in (-1, 1) for s in ("bank1_sign", "bank2_sign")):
        raise ValueError("Invalid MLC sign/order")
    for k in GUARDS:
        if not np.isfinite(p["diagnostic_guards"][k]) or p["diagnostic_guards"][k] <= 0:
            raise ValueError(f"Invalid guard {k}")
    if p["diagnostic_guards"]["min_matched_fraction"] > 1:
        raise ValueError("Invalid matched fraction")
    return p


def circular_delta(a, b):
    return (np.asarray(a) - np.asarray(b) + 180.) % 360. - 180.


def angle_map(v, m):
    return (m["sign"] * v + m["offset_deg"]) % 360.


def jaw_map(v, m):
    return (v[:, ::-1] if m["swap"] else v) * [m["first_sign"], m["second_sign"]]


def mlc_map(v, m):
    if v.ndim != 2 or v.shape[1] % 2:
        raise ValueError("Invalid MLC matrix")
    banks = np.split(v, 2, axis=1)
    a, b = (banks[m[f"dicom_bank{i}_log_bank"] - 1] for i in (1, 2))
    if m["reverse_pairs_in_both_banks"]:
        a, b = a[:, ::-1], b[:, ::-1]
    return np.column_stack((m["bank1_sign"] * a, m["bank2_sign"] * b))


def device_keys(plan):
    out = {}
    for k in ("X", "Y"):
        keys = [f"device_{d}_positions_mm" for d in (k, "ASYM" + k)
                if f"device_{d}_positions_mm" in plan]
        if len(keys) != 1:
            raise ValueError(f"Exactly one {k} jaw device required")
        out[k] = keys[0]
    out["MLCX"] = "device_MLCX_positions_mm"
    if set(k for k in plan if k.startswith("device_") and k.endswith("_positions_mm")) != set(out.values()):
        raise ValueError("Exactly X/Y jaws and MLCX supported")
    return out


def static_check(values, label, limit=None, angular=False):
    values = np.asarray(values, float)
    if np.isnan(values).all():
        return None
    if not np.isfinite(values).all():
        raise ValueError(f"{label}: partially unknown values")
    d = circular_delta(values, values[0]) if angular else values - values[0]
    span = float(np.max(np.abs(d)))
    if span > (1e-8 if limit is None else limit):
        raise ValueError(f"{label}: nonstatic or exceeds research guard ({span:.6g})")
    return float(values[0])


def prepare(plan, pm, log, lm, profile):
    if pm.get("schema") != "dosimetry.rtplan.v1" or lm.get("schema") != "dosimetry.trajectory.v1":
        raise ValueError("Unexpected input schema")
    if lm.get("truncated") is not False:
        raise ValueError("Truncated or unknown log completeness")
    for k in ("log_version", "axis_scale_code", "mlc_model_code"):
        if lm.get(k) != profile[k]:
            raise ValueError(f"Log/profile mismatch: {k}")
    if lm.get("subbeam_count", 0) > 1:
        raise ValueError("Multiple log subbeams cannot be assigned to one plan beam")
    if "samples_per_axis" in lm and lm["samples_per_axis"] != [1] * 15 + [122]:
        raise ValueError("Unsupported v5 axis sample layout")
    if "axis_enum" in lm and lm["axis_enum"] != list(range(12)) + [40, 41, 42, 50]:
        raise ValueError("Unsupported v5 axis ordering")
    n = lm["snapshot_count"]
    if n < 3 or not np.array_equal(log["snapshot"], np.arange(n)):
        raise ValueError("Invalid snapshot indices")
    if lm.get("mlc_leaf_count") != 120 or not np.array_equal(log["leaf_ids"], np.arange(1, 121)):
        raise ValueError("Only original 120-leaf log ordering supported")
    t = checked(log, "time_s", (n,))
    if np.any(np.diff(t) <= 0):
        raise ValueError("Non-increasing sample time")
    keys = device_keys(plan)
    widths = {2: [10.] * 10 + [5.] * 40 + [10.] * 10,
              3: [5.] * 14 + [2.5] * 32 + [5.] * 14}[lm["mlc_model_code"]]
    boundaries = checked(plan, "device_MLCX_boundaries_mm", (61,))
    if not np.allclose(np.diff(boundaries), widths, rtol=0, atol=1e-6):
        raise ValueError("DICOM/log MLC model widths differ")
    out = dict(snapshot=np.arange(n), time_s=t, leaf_ids=np.arange(1, 121),
               device_MLCX_boundaries_mm=boundaries.copy())
    maps, g = profile["mappings"], profile["diagnostic_guards"]
    report = dict(schema="dosimetry.mapped_trajectory.v1", coordinate_mapping_verified=False,
                  profile_name=profile["name"], profile_status="experimental",
                  source_snapshot_count=n, beam_number=pm["beam_number"],
                  fraction_group_number=pm["fraction_group_number"],
                  static_template_policy={}, expected_match={}, mu={}, geometry={})
    for kind in KINDS:
        mu = checked(log, "mu_" + kind, (n,))
        if abs(mu[0]) > 1e-6 or np.any(np.diff(mu) < 0) or mu[-1] <= mu[0]:
            raise ValueError(f"{kind}: requires nondecreasing MU from zero, no reset")
        # Start with observed change (not plan MU); an initial tiny representational offset is explicit.
        out["cumulative_mu_" + kind] = mu - mu[0]
        out["beam_hold_" + kind] = checked(log, "beam_hold_" + kind, (n,))
        out["control_point_" + kind] = checked(log, "control_point_" + kind, (n,))
        dm = np.diff(mu)
        hold = out["beam_hold_" + kind] != 0
        report["mu"][kind] = dict(source_start=float(mu[0]), total=float(mu[-1]-mu[0]),
            positive_intervals=int(np.sum(dm > 0)), zero_intervals=int(np.sum(dm == 0)),
            positive_mu_touching_nonzero_hold=float(dm[hold[:-1] | hold[1:]].sum()))
        for axis in AXES:
            v = angle_map(checked(log, axis + "_" + kind, (n,)), maps[axis])
            out[axis + "_candidate_" + kind] = v
            if axis == "gantry_deg":
                if np.any(np.isclose(np.abs(circular_delta(v[1:], v[:-1])), 180., rtol=0, atol=1e-7)):
                    raise ValueError("Ambiguous 180 degree snapshot rotation")
                out[axis + "_" + kind] = v
        for axis in ("X", "Y"):
            raw = np.column_stack([checked(log, f"jaw_{axis.lower()}{j}_mm_{kind}", (n,)) for j in (1, 2)])
            out[keys[axis] + "_" + kind] = jaw_map(raw, maps[axis])
        out[keys["MLCX"] + "_" + kind] = mlc_map(checked(log, f"mlc_{kind}_mm", (n, 120)), maps["MLCX"])
        mlc = out[keys["MLCX"] + "_" + kind]
        gaps = mlc[:, 60:] - mlc[:, :60]
        report["geometry"][kind] = dict(negative_leaf_gap_count=int(np.sum(gaps < 0)),
            minimum_leaf_gap_mm=float(gaps.min()))
        for axis in ("X", "Y"):
            j = out[keys[axis] + "_" + kind]
            if np.any(j[:, 1] < j[:, 0]):
                raise ValueError(f"{kind}: mapped {axis} jaws cross")
    # Candidate ranking alone is not a beam identity check; require agreement with this template.
    pmu = checked(plan, "cumulative_mu")
    ncp = len(pmu)
    lmu = out["cumulative_mu_expected"]
    if abs(lmu[-1] / pmu[-1] - 1) > g["max_relative_mu_difference"]:
        raise ValueError("Plan vs log expected total MU exceeds research guard")
    for kind in KINDS:
        if abs(out["cumulative_mu_" + kind][-1] / pmu[-1] - 1) > g["max_relative_mu_difference"]:
            raise ValueError(f"{kind}: total MU differs from selected plan beyond guard")
    i, l, r, f, skipped = align(pmu, lmu, "normalized")
    if len(i) < 3 or len(i) / ncp < g["min_matched_fraction"]:
        raise ValueError("Too few unambiguous aligned control points")
    report["expected_match"].update(matched_control_points=len(i), plan_control_points=ncp,
        skipped=skipped, plan_mu=float(pmu[-1]), expected_mu_relative_difference=float(lmu[-1]/pmu[-1]-1))
    for axis, key, threshold, angular in [
        ("gantry_deg", "gantry_deg", g["max_gantry_rms_deg"], True),
        ("X", keys["X"], g["max_jaw_rms_mm"], False),
        ("Y", keys["Y"], g["max_jaw_rms_mm"], False),
        ("MLCX", keys["MLCX"], g["max_mlc_rms_mm"], False),
    ]:
        v = interp(out[key+"_expected"], l, r, f, angular)
        score = metrics(v, checked(plan, key)[i], angular)
        report["expected_match"][axis] = score
        if score["rms"] > threshold:
            raise ValueError(f"{axis}: expected geometry RMS {score['rms']:.6g} exceeds research guard {threshold}")
    for axis in ("collimator_deg", "couch_rotation_deg"):
        val = static_check(plan[axis], "template " + axis, angular=True)
        if val is None:
            raise ValueError("Missing template " + axis)
        direction_key = axis.replace("_deg", "_direction").replace("couch_rotation_direction", "couch_direction")
        if np.any(plan[direction_key][:-1] != "NONE"):
            raise ValueError(f"{axis}: template direction must be static NONE")
        rec = {"source": "static original RTPLAN", "value_deg": val, "candidate_not_applied": True}
        for kind in KINDS:
            candidate = out[axis + "_candidate_" + kind]
            err = float(np.max(np.abs(circular_delta(candidate, val))))
            if err > g["max_static_angle_difference_deg"]:
                raise ValueError(f"{axis}: {kind} candidate differs from static template by {err:.6g} deg")
            out[axis + "_" + kind] = np.full(n, val % 360.)
            rec["max_candidate_difference_deg_" + kind] = err
        report["static_template_policy"][axis] = rec
    for axis in ("couch_vertical_mm", "couch_longitudinal_mm", "couch_lateral_mm", "couch_pitch_deg", "couch_roll_deg"):
        angle = axis.endswith("_deg")
        limit = g["max_static_angle_difference_deg" if angle else "max_static_translation_difference_mm"]
        val = static_check(plan[axis], "template " + axis, angular=angle)
        a, e = (axis + "_" + k in log for k in KINDS)
        if a != e or (not a and not angle):
            raise ValueError("Missing couch data: " + axis)
        rec = {"source": "static original RTPLAN", "value": val, "log_coordinate_transform": "not established"}
        if a:
            actual, expected = (checked(log, axis+"_"+k, (n,)) for k in KINDS)
            for k, v in zip(KINDS, (actual, expected)):
                static_check(v, axis+"_"+k, limit, angle)
            diff = float(np.max(np.abs(circular_delta(actual, expected) if angle else actual-expected)))
            if diff > limit:
                raise ValueError(f"{axis}: actual-expected discrepancy {diff:.6g} exceeds guard")
            rec["max_native_actual_expected_difference"] = diff
        if angle:
            direction_key = axis.replace("_deg", "_direction")
            if np.any(~np.isin(plan[direction_key][:-1], ("", "NONE"))):
                raise ValueError(f"{axis}: source indicates rotation")
        report["static_template_policy"][axis] = rec
    report["warnings"] = [
        "Experimental native-to-IEC candidate; matching errors do not validate physical delivery.",
        "Static collimator/couch use original plan geometry; no patient-coordinate couch transform.",
        "All original snapshots and zero-MU intervals retained; timestamps/holds are not DICOM timing.",
        "Negative leaf gaps (if any) are not clipped. Backend interpretation needs independent verification."
    ]
    return out, report
