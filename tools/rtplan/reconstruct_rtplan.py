#!/usr/bin/env python3
"""Create offline research-only RTPLAN candidates from a matched phantom RTPLAN/log."""
from __future__ import annotations

import argparse
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import inspect
import json
from pathlib import Path
import shutil
import sys
import tempfile
import numpy as np
import pydicom
from pydicom.dataset import Dataset, FileDataset, FileMetaDataset
from pydicom.datadict import dictionary_VR, tag_for_keyword
from pydicom.sequence import Sequence
from pydicom.uid import ExplicitVRLittleEndian, RTPlanStorage, generate_uid

from parse_rtplan import read_beam, validate_plan, indexed, SCALARS, DIRECTIONS
from coordinate_transform import read_profile, prepare, static_check, circular_delta, device_keys, KINDS


def digest(path):
    with open(path, "rb") as f:
        sha = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b""):
            sha.update(block)
        return sha.hexdigest()


def load_npz(path):
    with np.load(path, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def read_trajectory(path):
    """Decode VOSTL locally or reuse the exact NPZ and metadata contract."""
    path = Path(path)
    if path.suffix.lower() == ".npz":
        return load_npz(path), json.loads(path.with_name("summary.json").read_text())
    if path.suffix.lower() != ".bin":
        raise ValueError("Expected an original trajectory.npz or a local VOSTL .bin")
    with path.open("rb") as stream:
        if not stream.read(16).startswith(b"VOSTL"):
            raise ValueError("Missing VOSTL signature")
    try:
        from pylinac import TrajectoryLog
        directory = str(Path(__file__).resolve().parents[1] / "trajectory")
        if directory not in sys.path:
            sys.path.insert(0, directory)
        from parse_trajectory import extract
    except ImportError as exc:
        raise ValueError("Binary input needs the trajectory parser and its requirements.txt") from exc
    try:
        # extract reads the unfiltered axes, including all hold and zero-MU samples.
        return extract(TrajectoryLog(str(path), exclude_beam_off=False))
    except Exception as exc:
        raise ValueError(f"Cannot decode trajectory binary ({type(exc).__name__})") from exc


def copy_tags(src, dest, tags):
    for tag in tags:
        if tag in src:
            # pydicom 2.4 DataElements may point back to their parent Dataset.
            # Rebuild only selected values so no parent graph or private data is copied.
            elem = src[tag]
            if elem.tag.is_private:
                continue
            if elem.VR == "SQ":
                value = Sequence()
                for old in elem.value:
                    new = Dataset()
                    copy_tags(old, new, old.keys())
                    value.append(new)
            else:
                value = deepcopy(elem.value)
            dest.add_new(elem.tag, elem.VR, value)


def item(**kw):
    d = Dataset()
    for k, v in kw.items():
        setattr(d, k, v)
    return d


def ds_string(value):
    """Bound DS to 16 characters; use decimal strings, no unbounded float repr."""
    value = float(value)
    if not np.isfinite(value):
        raise ValueError("Nonfinite DICOM decimal")
    s = format(value, ".12g")
    if len(s) > 16:
        s = format(value, ".10g")
    if len(s) > 16:
        raise ValueError("DICOM decimal overflow")
    return s


def format_scalar(tag, value):
    """DS is textual; FL/FD must be numeric binary floating point."""
    vr = dictionary_VR(tag_for_keyword(tag))
    if not np.isfinite(float(value)):
        raise ValueError(f"Nonfinite {tag}")
    if vr in ("FL", "FD"):
        return float(value)
    if vr == "DS":
        return ds_string(value)
    raise ValueError(f"Unsupported static scalar VR {vr} for {tag}")


def save_research_dicom(ds, path):
    """Write explicit-VR little-endian Part 10 using pydicom 2.x or 3.x API."""
    if ds.file_meta.TransferSyntaxUID != ExplicitVRLittleEndian:
        raise ValueError("Research writer requires Explicit VR Little Endian")
    if "enforce_file_format" in inspect.signature(pydicom.dcmwrite).parameters:
        pydicom.dcmwrite(path, ds, enforce_file_format=True)
    else:
        # pydicom 2.x requires legacy encoding properties to agree with the file meta.
        ds.is_little_endian = True
        ds.is_implicit_VR = False
        pydicom.dcmwrite(path, ds, write_like_original=False)


def rotation_directions(values, cw_sign):
    """Shortest local motion, with the CW sense established from the source beam."""
    a = np.asarray([float(ds_string(v % 360.)) % 360. for v in values])
    d = circular_delta(a[1:], a[:-1])
    if np.any(np.isclose(np.abs(d), 180., rtol=0, atol=1e-7)):
        raise ValueError("Ambiguous gantry rotation between adjacent snapshots")
    return a, np.concatenate((np.where(d == 0, "NONE", np.where(d*cw_sign > 0, "CW", "CC")), ["NONE"]))


def source_gantry_sense(plan):
    a = plan["gantry_deg"]
    d = circular_delta(a[1:], a[:-1])
    directions = plan["gantry_direction"][:-1]
    signs = set()
    for delta, direction in zip(d, directions):
        if abs(delta) < 1e-8:
            if direction != "NONE":
                raise ValueError("Source gantry equal-angle non-NONE rotation is ambiguous")
        else:
            if direction not in ("CW", "CC") or abs(delta) >= 180.-1e-7:
                raise ValueError("Source gantry rotation direction cannot establish short-arc sense")
            signs.add(int(np.sign(delta)) * (1 if direction == "CW" else -1))
    if len(signs) != 1:
        raise ValueError("Need consistent moving gantry in template to establish CW/CC sense")
    # IEC gantry CW increases angle. Refuse a conflicting template, rather than infer a different convention.
    if signs != {1}:
        raise ValueError("Source gantry direction conflicts with increasing IEC gantry angle for CW")
    return 1


def template_parameters(source, beam_number, fraction_group, plan, pm):
    beams, groups = validate_plan(source)
    b, fg = beams[beam_number], groups[fraction_group]
    if b.get("BeamType") != "DYNAMIC":
        raise ValueError("First research writer supports dynamic photon plans only")
    for k in ("NumberOfWedges", "NumberOfCompensators", "NumberOfBlocks", "NumberOfBoli"):
        if int(b.get(k, 0) or 0):
            raise ValueError(f"Unsupported beam modifier {k}")
    for k in ("WedgeSequence", "CompensatorSequence", "BlockSequence", "ApplicatorSequence",
              "ReferencedBolusSequence", "GeneralAccessorySequence", "EnhancedRTBeamLimitingDeviceSequence",
              "ReferencedReferenceImageSequence"):
        if b.get(k) and k != "ReferencedReferenceImageSequence":
            raise ValueError(f"Unsupported beam geometry/accessory {k}")
    # Fail closed for unrecognized public CP elements; known derived dose/ref/surface fields are deliberately not copied.
    supported = set(SCALARS.values()) | set(DIRECTIONS.values()) | {
        "ControlPointIndex", "CumulativeMetersetWeight", "BeamLimitingDevicePositionSequence", "IsocenterPosition",
        "ReferencedDoseReferenceSequence", "ReferencedDoseSequence", "ReferencedReferenceImageSequence",
        "SurfaceEntryPoint", "ExternalContourEntryPoint", "SourceToExternalContourDistance"}
    for cp in b.ControlPointSequence:
        for e in cp:
            if not e.tag.is_private and e.keyword not in supported:
                raise ValueError(f"Unsupported public source CP element {e.keyword or e.tag}")
    isocenter = plan["isocenter_patient_mm"]
    if not np.isfinite(isocenter).all() or not np.allclose(isocenter, isocenter[0], rtol=0, atol=1e-8):
        raise ValueError("Need known constant patient-coordinate isocenter")
    fixed = {}
    for k, tag in SCALARS.items():
        if k in ("gantry_deg", "collimator_deg", "couch_rotation_deg", "dose_rate_set", "ssd_mm"):
            continue
        v = static_check(plan[k], "template " + k, angular=k.endswith("_deg"))
        if v is not None:
            fixed[tag] = format_scalar(tag, v)
    for k, tag in DIRECTIONS.items():
        if k in ("gantry_direction", "collimator_direction", "couch_direction"):
            continue
        if np.any(~np.isin(plan[k][:-1], ("", "NONE"))):
            raise ValueError(f"Unsupported nonstatic {tag}")
        if np.any(plan[k] != ""):
            fixed[tag] = "NONE"
    if "NominalBeamEnergy" not in fixed:
        raise ValueError("Missing nominal beam energy")
    if not pm.get("source_axis_distance_mm") or not b.get("TreatmentMachineName"):
        raise ValueError("Template must specify SAD and treatment machine")
    # Dose rate is a planned setpoint, not reconstructed time or dose rate. Keep only constant original values.
    rate = plan["dose_rate_set"]
    if np.isfinite(rate).all() and np.allclose(rate, rate[0], atol=1e-8, rtol=0):
        fixed["DoseRateSet"] = ds_string(rate[0])
    fixed["IsocenterPosition"] = [ds_string(x) for x in isocenter[0]]
    return b, fg, fixed, source_gantry_sense(plan)


def check_source_identity(source):
    for tag in ("StudyInstanceUID", "SOPInstanceUID", "RTPlanGeometry"):
        if not source.get(tag):
            raise ValueError(f"Template missing {tag}")
    if source.RTPlanGeometry == "PATIENT" and not source.get("ReferencedStructureSetSequence"):
        raise ValueError("PATIENT plan missing original structure set reference")
    if source.RTPlanGeometry not in ("PATIENT", "TREATMENT_DEVICE"):
        raise ValueError("Unsupported RTPlanGeometry")


def create_plan(source, beam_number, fraction_group, plan, pm, mapped, kind):
    """New isolated single-beam RP. Does not send, import, or approve any DICOM object."""
    if kind not in KINDS:
        raise ValueError("Unknown reconstruction kind")
    b, fg, fixed, cw_sign = template_parameters(source, beam_number, fraction_group, plan, pm)
    check_source_identity(source)
    d = Dataset()
    copy_tags(source, d, (
        "SpecificCharacterSet", "PatientName", "PatientID", "PatientBirthDate", "PatientSex", "IssuerOfPatientID",
        "StudyInstanceUID", "StudyDate", "StudyTime", "ReferringPhysicianName", "StudyID", "AccessionNumber",
        "FrameOfReferenceUID", "PositionReferenceIndicator", "RTPlanGeometry", "ReferencedStructureSetSequence", "PatientPosition",
        "PatientIdentityRemoved", "DeidentificationMethod", "DeidentificationMethodCodeSequence"))
    for k in ("PatientName", "PatientID", "PatientBirthDate", "PatientSex", "StudyDate", "StudyTime",
              "ReferringPhysicianName", "StudyID", "AccessionNumber"):
        if k not in d:
            setattr(d, k, "")
    d.OperatorsName = ""
    if "FrameOfReferenceUID" in d and "PositionReferenceIndicator" not in d:
        d.PositionReferenceIndicator = ""
    d.SOPClassUID = RTPlanStorage
    d.SOPInstanceUID = generate_uid()
    d.SeriesInstanceUID = generate_uid()
    d.Modality = "RTPLAN"
    d.SeriesNumber = 900
    d.InstanceNumber = 1
    d.SeriesDescription = "EXPERIMENTAL LOG DOSE RESEARCH - NOT FOR TREATMENT"
    d.Manufacturer = "Dosimetry Toolkit"
    d.SoftwareVersions = "0.4.0"
    d.RTPlanLabel = "LOG_" + kind.upper() + "_MC"  # <= 16 chars
    d.RTPlanName = f"Experimental log-{kind} for offline Monte Carlo research"
    d.RTPlanDescription = "UNVALIDATED RESEARCH COPY ONLY. NOT FOR DELIVERY OR CLINICAL DECISIONS."
    now = datetime.now(timezone.utc)
    d.RTPlanDate, d.RTPlanTime = now.strftime("%Y%m%d"), now.strftime("%H%M%S")
    d.ApprovalStatus = "UNAPPROVED"
    setup = indexed(source.get("PatientSetupSequence", []), "PatientSetupNumber")
    if "ReferencedPatientSetupNumber" in b or setup:
        if "ReferencedPatientSetupNumber" in b:
            number = int(b.ReferencedPatientSetupNumber)
        elif len(setup) == 1:
            number = next(iter(setup))
        else:
            raise ValueError("Ambiguous source patient setup")
        if number not in setup:
            raise ValueError("Source beam patient setup reference is missing")
        # Only geometry-related setup fields, not arbitrary source metadata.
        st = Dataset()
        copy_tags(setup[number], st, ("PatientSetupNumber", "PatientPosition", "PatientAdditionalPosition",
            "SetupTechnique", "TableTopVerticalSetupDisplacement", "TableTopLongitudinalSetupDisplacement",
            "TableTopLateralSetupDisplacement"))
        d.PatientSetupSequence = Sequence([st])
    rb = Dataset()
    copy_tags(b, rb, ("BeamNumber", "BeamType", "RadiationType", "TreatmentDeliveryType",
        "TreatmentMachineName", "PrimaryDosimeterUnit", "SourceAxisDistance", "BeamLimitingDeviceSequence",
        "ReferencedPatientSetupNumber", "HighDoseTechniqueType", "PrimaryFluenceModeSequence"))
    rb.BeamName = "LOG_" + kind.upper()
    rb.BeamDescription = "Research reconstruction, no treatment delivery"
    for k in ("NumberOfWedges", "NumberOfCompensators", "NumberOfBlocks", "NumberOfBoli"):
        setattr(rb, k, 0)
    mu = mapped["cumulative_mu_" + kind]
    # Use actual observed total MU in the fraction reference. CP weights share a final value of 1.
    weights = mu / mu[-1]
    weight_strings = [ds_string(x) for x in weights]
    if np.any((np.diff(weights) > 0) & (np.diff(np.array(weight_strings, float)) <= 0)):
        raise ValueError("DICOM DS weight precision collapses a positive MU interval")
    angles, directions = rotation_directions(mapped["gantry_deg_"+kind], cw_sign)
    keys = device_keys(plan)
    device_names = {axis: key[len("device_"):-len("_positions_mm")] for axis, key in keys.items()}
    # C.8.8.14: all devices at CP0. At later CPs, only devices varying
    # anywhere in this beam. Compare the serialized values to avoid false motion.
    variable = set()
    for axis, key in keys.items():
        positions = mapped[key + "_" + kind]
        if np.any(positions != positions[0]):
            first = [ds_string(x) for x in positions[0]]
            if any([ds_string(x) for x in row] != first for row in positions[1:]):
                variable.add(axis)
    seq = []
    for i, w in enumerate(weight_strings):
        cp = item(ControlPointIndex=i, CumulativeMetersetWeight=w,
                  GantryAngle=ds_string(angles[i]), GantryRotationDirection=str(directions[i]),
                  BeamLimitingDeviceAngle=ds_string(mapped["collimator_deg_"+kind][i]),
                  BeamLimitingDeviceRotationDirection="NONE",
                  PatientSupportAngle=ds_string(mapped["couch_rotation_deg_"+kind][i]),
                  PatientSupportRotationDirection="NONE")
        for tag, value in fixed.items():
            setattr(cp, tag, value)
        devices = [
            item(RTBeamLimitingDeviceType=device_names[axis],
                 LeafJawPositions=[ds_string(x) for x in mapped[key+"_"+kind][i]])
            for axis, key in keys.items() if i == 0 or axis in variable]
        if devices:
            cp.BeamLimitingDevicePositionSequence = Sequence(devices)
        seq.append(cp)
    rb.NumberOfControlPoints = len(seq)
    rb.FinalCumulativeMetersetWeight = "1"
    rb.ControlPointSequence = Sequence(seq)
    d.BeamSequence = Sequence([rb])
    # Single beam, one reconstructed fraction; do not carry stale dose coefficients or prescribed fraction doses.
    ref = item(ReferencedBeamNumber=int(beam_number), BeamMeterset=ds_string(mu[-1]))
    d.FractionGroupSequence = Sequence([item(FractionGroupNumber=int(fraction_group),
        NumberOfFractionsPlanned=1, NumberOfBeams=1, NumberOfBrachyApplicationSetups=0,
        ReferencedBeamSequence=Sequence([ref]))])
    d.remove_private_tags()
    fm = FileMetaDataset()
    fm.MediaStorageSOPClassUID = RTPlanStorage
    fm.MediaStorageSOPInstanceUID = d.SOPInstanceUID
    fm.TransferSyntaxUID = ExplicitVRLittleEndian
    return FileDataset(None, d, file_meta=fm, preamble=b"\0"*128)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan", required=True, type=Path)
    p.add_argument("--trajectory", required=True, type=Path, help="Parser NPZ or VOSTL .bin")
    p.add_argument("--mapping", required=True, type=Path)
    p.add_argument("--beam-number", required=True, type=int)
    p.add_argument("--fraction-group", required=True, type=int)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--kind", choices=("actual", "expected", "both"), default="both")
    p.add_argument("--accept-experimental-mapping", action="store_true")
    p.add_argument("--write-dicom", action="store_true", help="otherwise numeric preview only")
    p.add_argument("--confirm-phantom", action="store_true", help="confirm authorized matching non-patient phantom template/log; not clinical authorization")
    p.add_argument("--allow-positive-mu-at-hold", action="store_true",
                   help="explicitly allow reported positive MU adjoining a nonzero hold sample; not a dose correction")
    args = p.parse_args(argv)
    stage = None
    try:
        if not args.accept_experimental_mapping:
            raise ValueError("Explicit --accept-experimental-mapping required")
        if args.write_dicom and not args.confirm_phantom:
            raise ValueError("DICOM export requires --confirm-phantom")
        out = args.out.expanduser().absolute()
        if out.exists():
            raise ValueError("Output directory exists; will not overwrite")
        src_path, log_path, prof_path = (x.expanduser() for x in (args.plan, args.trajectory, args.mapping))
        log, lm = read_trajectory(log_path)
        profile = read_profile(prof_path)
        source = pydicom.dcmread(src_path, stop_before_pixels=True)
        plan, pm = read_beam(source, args.beam_number, args.fraction_group)
        mapped, report = prepare(plan, pm, log, lm, profile)
        report["input_sha256"] = {k:digest(v) for k,v in {"plan":src_path, "trajectory":log_path,
                                  "profile":prof_path}.items()}
        report["trajectory_format"] = log_path.suffix.lower()[1:]
        if report["trajectory_format"] == "npz":
            report["input_sha256"]["trajectory_metadata"] = digest(log_path.with_name("summary.json"))
        report["profile"] = profile
        report["dicom_written"] = False
        try:
            check_source_identity(source)
            template_parameters(source, args.beam_number, args.fraction_group, plan, pm)
            report["writer_preflight"] = {"passed": True, "note": "Template subset only, not backend or IOD validation"}
        except (ValueError, KeyError, TypeError) as exc:
            report["writer_preflight"] = {"passed": False, "reason": str(exc)}
            if args.write_dicom:
                raise ValueError(f"Writer preflight: {exc}") from exc
        report["plan_geometry"] = str(source.get("RTPlanGeometry", ""))
        report["planned_control_point_count"] = pm["control_point_count"]
        report["sampling_policy"] = "One CP per original snapshot, including zero MU portions; no temporal compression"
        report["kind"] = args.kind
        report["phantom_confirmed_by_operator"] = args.confirm_phantom
        report["clinical_use"] = False
        report["dicom_validation_scope"] = "Numeric readback only; not full DICOM IOD/clinical/backend validation"
        out.parent.mkdir(parents=True, exist_ok=True)
        stage = Path(tempfile.mkdtemp(prefix=".rtplan-research-", dir=out.parent))
        np.savez_compressed(stage/"mapped_trajectory.npz", **mapped)
        report["mapped_trajectory_sha256"] = digest(stage/"mapped_trajectory.npz")
        if args.write_dicom:
            from validate_rtplan import validate
            report["roundtrip"] = {}
            for kind in (KINDS if args.kind == "both" else (args.kind,)):
                if report["mu"][kind]["positive_mu_touching_nonzero_hold"] > 0 and not args.allow_positive_mu_at_hold:
                    raise ValueError(f"{kind}: positive MU adjoining nonzero hold; inspect preview and explicitly acknowledge")
                derived = create_plan(source, args.beam_number, args.fraction_group, plan, pm, mapped, kind)
                path = stage / f"RP_RESEARCH_{kind}.dcm"
                save_research_dicom(derived, path)
                report["roundtrip"][kind] = validate(pydicom.dcmread(path), mapped, kind,
                    args.beam_number, args.fraction_group, source)
            report["dicom_written"] = True
        report["positive_hold_acknowledged"] = bool(args.allow_positive_mu_at_hold)
        (stage / "reconstruction_summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        if out.exists():
            raise FileExistsError(out)
        stage.rename(out)
        stage = None
        print(f"Experimental output: {out}")
        for kind in KINDS:
            print(f"{kind}: {report['mu'][kind]['total']:.9f} MU, {len(mapped['snapshot'])} snapshots")
        print("DICOM written:" , report["dicom_written"], "| Coordinate mapping verified: False")
    except (ValueError, KeyError, OSError, TypeError, IndexError) as e:
        p.exit(1, f"Reconstruction failed: {e}\n")
    finally:
        if stage is not None:
            shutil.rmtree(stage, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
