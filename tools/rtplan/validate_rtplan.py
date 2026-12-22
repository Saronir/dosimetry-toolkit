#!/usr/bin/env python3
"""Read back a research RTPLAN and compare it to the mapped snapshot arrays (not a clinical validator)."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
import pydicom
from parse_rtplan import read_beam, validate_plan
from coordinate_transform import circular_delta, device_keys


def validate_common(ds, source=None, *, missing_type2=None):
    if ds.get("ApprovalStatus") != "UNAPPROVED" or "RESEARCH" not in str(ds.get("RTPlanDescription", "")):
        raise ValueError("Missing research designation")
    if ds.file_meta.MediaStorageSOPClassUID != ds.SOPClassUID:
        raise ValueError("File meta SOP class mismatch")
    required = ["OperatorsName"]
    if "FrameOfReferenceUID" in ds:
        required.append("PositionReferenceIndicator")
    missing = [k for k in required if k not in ds]
    if missing_type2 is not None:
        missing_type2.extend(missing)
    elif missing:
        raise ValueError("Missing Type 2 attributes: " + ", ".join(missing))
    if ds.file_meta.MediaStorageSOPInstanceUID != ds.SOPInstanceUID:
        raise ValueError("File meta SOP instance mismatch")
    if source is not None:
        if ds.SOPInstanceUID == source.SOPInstanceUID or ds.SeriesInstanceUID == source.SeriesInstanceUID:
            raise ValueError("New SOP and series UIDs required")
        if ds.StudyInstanceUID != source.StudyInstanceUID:
            raise ValueError("Study association changed")
        for k in ("ReferencedStructureSetSequence", "FrameOfReferenceUID"):
            if source.get(k) != ds.get(k):
                raise ValueError(f"Template association changed: {k}")
    for e in ds.iterall():
        if e.tag.is_private or e.keyword in ("DoseReferenceSequence", "ReferencedDoseReferenceSequence",
                "ReferencedDoseSequence", "BeamDose", "BeamDoseSpecificationPoint", "DigitalSignaturesSequence"):
            raise ValueError(f"Unexpected private or stale dose element {e.tag}")


def validate_beam(ds, mapped, kind, beam_number, fraction_group, source=None):
    if kind not in ("actual", "expected"):
        raise ValueError("Unknown expected/actual selection")
    a, s = read_beam(ds, beam_number, fraction_group)
    if len(a["control_point_index"]) != len(mapped["snapshot"]):
        raise ValueError("Control point count mismatch")
    scores = {}
    keys = ["cumulative_mu", "gantry_deg", "collimator_deg", "couch_rotation_deg", *device_keys(a).values()]
    for key in keys:
        x, y = a[key], mapped[key+"_"+kind]
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError(f"{key}: missing or nonfinite geometry")
        if x.shape != y.shape:
            raise ValueError(f"{key}: shape mismatch")
        e = circular_delta(x, y) if key.endswith("_deg") else x-y
        max_abs = float(np.max(np.abs(e)))
        if max_abs > 1e-7:
            raise ValueError(f"{key}: readback residual {max_abs:.6g}")
        scores[key] = max_abs
    if not np.array_equal(a["device_MLCX_boundaries_mm"], mapped["device_MLCX_boundaries_mm"]):
        raise ValueError("Leaf position boundaries changed")
    if np.any((np.diff(mapped["cumulative_mu_"+kind]) > 0) != (np.diff(a["cumulative_mu"]) > 0)):
        raise ValueError("Positive/zero MU interval pattern changed")
    d = circular_delta(a["gantry_deg"][1:], a["gantry_deg"][:-1])
    dirs = np.concatenate((np.where(d == 0, "NONE", np.where(d > 0, "CW", "CC")), ["NONE"]))
    if np.any(np.isclose(np.abs(d), 180., rtol=0, atol=1e-7)):
        raise ValueError("Ambiguous serialized gantry step")
    if not np.array_equal(dirs, a["gantry_direction"]):
        raise ValueError("Serialized gantry direction inconsistent with local angular motion")
    if np.any(a["collimator_direction"] != "NONE") or np.any(a["couch_direction"] != "NONE"):
        raise ValueError("Static collimator or couch direction changed")
    if source is not None:
        original, _ = read_beam(source, beam_number, fraction_group)
        if not np.array_equal(a["device_MLCX_boundaries_mm"], original["device_MLCX_boundaries_mm"]):
            raise ValueError("Source leaf position boundaries changed")
        for k in ("collimator_deg", "couch_rotation_deg"):
            diff = circular_delta(a[k], original[k][0])
            if not np.isfinite(diff).all() or np.max(np.abs(diff)) > 1e-7:
                raise ValueError(f"Static source geometry changed: {k}")
        for k in ("isocenter_patient_mm", "energy_nominal_mev", "couch_vertical_mm", "couch_longitudinal_mm",
                  "couch_lateral_mm", "couch_pitch_deg", "couch_roll_deg", "gantry_pitch_deg", "table_eccentric_deg",
                  "table_eccentric_axis_mm"):
            if np.isnan(original[k]).all():
                if not np.isnan(a[k]).all():
                    raise ValueError(f"Unknown source geometry assigned: {k}")
            elif not np.allclose(a[k], original[k][0], rtol=0, atol=1e-7):
                raise ValueError(f"Static source geometry changed: {k}")
    moving = dirs[:-1][dirs[:-1] != "NONE"]
    leaves = a["device_MLCX_positions_mm"]
    first, second = np.split(leaves, 2, axis=1)
    gaps = second - first
    return dict(numeric_roundtrip_passed=True, clinical_validation=False,
                gantry_intervals={k: int(np.sum(dirs[:-1] == k)) for k in ("CW", "CC", "NONE")},
                gantry_reversals=int(np.sum(moving[1:] != moving[:-1])),
                gantry_reversals_include_zero_mu_motion=True,
                negative_leaf_gaps=int(np.sum(gaps < 0)), minimum_leaf_gap_mm=float(gaps.min()),
                control_points=s["control_point_count"], final_mu=s["beam_mu_per_fraction"],
                zero_mu_intervals=s["zero_mu_intervals"], maximum_absolute_residuals=scores)


def validate(ds, mapped, kind, beam_number, fraction_group, source=None):
    beams, groups = validate_plan(ds)
    if len(beams) != 1 or len(groups) != 1:
        raise ValueError("Expected isolated one-beam one-fraction-group research plan")
    validate_common(ds, source)
    if int(groups[fraction_group].NumberOfFractionsPlanned) != 1 or int(groups[fraction_group].NumberOfBeams) != 1:
        raise ValueError("Expected one reconstructed fraction and beam")
    return validate_beam(ds, mapped, kind, beam_number, fraction_group, source)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan", required=True,type=Path)
    p.add_argument("--mapped", required=True,type=Path)
    p.add_argument("--kind",choices=("actual","expected"), required=True)
    p.add_argument("--beam-number",type=int,required=True)
    p.add_argument("--fraction-group",type=int,required=True)
    p.add_argument("--source-plan",type=Path,required=True)
    a=p.parse_args(argv)
    try:
        with np.load(a.mapped,allow_pickle=False) as f:
            m={k:f[k] for k in f.files}
        r=validate(pydicom.dcmread(a.plan),m,a.kind,a.beam_number,a.fraction_group,pydicom.dcmread(a.source_plan))
        print(json.dumps(r,indent=2,allow_nan=False))
    except (ValueError,KeyError,OSError,TypeError) as e:
        p.exit(1,f"Validation failed: {e}\n")
    return 0


if __name__=="__main__":
    raise SystemExit(main())
