#!/usr/bin/env python3
"""Read-only conventional photon RT Plan extraction for research comparison."""
from __future__ import annotations
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import tempfile
import numpy as np
import pydicom
from pydicom.uid import RTPlanStorage

SCHEMA="dosimetry.rtplan.v1"
SCALARS={
 "gantry_deg":"GantryAngle", "collimator_deg":"BeamLimitingDeviceAngle",
 "couch_rotation_deg":"PatientSupportAngle",
 "couch_vertical_mm":"TableTopVerticalPosition","couch_longitudinal_mm":"TableTopLongitudinalPosition",
 "couch_lateral_mm":"TableTopLateralPosition","couch_pitch_deg":"TableTopPitchAngle",
 "couch_roll_deg":"TableTopRollAngle","gantry_pitch_deg":"GantryPitchAngle",
 "table_eccentric_deg":"TableTopEccentricAngle","table_eccentric_axis_mm":"TableTopEccentricAxisDistance",
 "energy_nominal_mev":"NominalBeamEnergy","dose_rate_set":"DoseRateSet",
 "ssd_mm":"SourceToSurfaceDistance",
}
DIRECTIONS={
 "gantry_direction":"GantryRotationDirection",
 "collimator_direction":"BeamLimitingDeviceRotationDirection",
 "couch_direction":"PatientSupportRotationDirection",
 "couch_pitch_direction":"TableTopPitchRotationDirection",
 "couch_roll_direction":"TableTopRollRotationDirection",
 "table_eccentric_direction":"TableTopEccentricRotationDirection",
 "gantry_pitch_direction":"GantryPitchRotationDirection",
}
DEVICES={"X","Y","ASYMX","ASYMY","MLCX","MLCY"}

def num(v,name,optional=False):
    if v is None or (isinstance(v,str) and not v.strip()):
        if optional: return float("nan")
        raise ValueError(f"Missing {name}")
    try: f=float(v)
    except (ValueError,TypeError) as e: raise ValueError(f"Invalid {name}") from e
    if not math.isfinite(f):raise ValueError(f"Nonfinite {name}")
    return f

def integer(v,name):
    f=num(v,name)
    if f!=int(f):raise ValueError(f"Noninteger {name}")
    return int(f)

def vector(v,length,name,optional=False):
    if v is None or (isinstance(v,str) and not v.strip()):
        if optional:return np.full(length,np.nan)
        raise ValueError(f"Missing {name}")
    arr=np.asarray(v,dtype=float)
    if arr.shape!=(length,) or not np.isfinite(arr).all():raise ValueError(f"Invalid {name}; expected {length} finite values")
    return arr

def indexed(items,key):
    out={}
    for item in items:
        k=integer(getattr(item,key,None),key)
        if k in out:raise ValueError(f"Duplicate {key} {k}")
        out[k]=item
    return out

def validate_plan(ds):
    if str(getattr(ds,"SOPClassUID",""))!=str(RTPlanStorage) or getattr(ds,"Modality","")!="RTPLAN":
        raise ValueError("Input is not a conventional DICOM RT Plan Storage object")
    beams=indexed(getattr(ds,"BeamSequence",[]),"BeamNumber")
    groups=indexed(getattr(ds,"FractionGroupSequence",[]),"FractionGroupNumber")
    if not beams or not groups:raise ValueError("Missing BeamSequence or FractionGroupSequence")
    return beams,groups

def inventory(ds):
    beams,groups=validate_plan(ds)
    out={"schema":SCHEMA,"beams":[],"fraction_groups":[]}
    for number,b in beams.items():
        out["beams"].append(dict(beam_number=number,beam_type=str(b.get("BeamType","")),
            radiation_type=str(b.get("RadiationType","")),delivery_type=str(b.get("TreatmentDeliveryType","")),
            primary_dosimeter_unit=str(b.get("PrimaryDosimeterUnit","")),control_points=integer(b.get("NumberOfControlPoints",0),"NumberOfControlPoints")))
    for number,g in groups.items():
        refs=indexed(g.get("ReferencedBeamSequence",[]),"ReferencedBeamNumber")
        row=dict(fraction_group_number=number,number_of_fractions_planned=None,referenced_beams=[])
        if g.get("NumberOfFractionsPlanned") not in (None,""):
            row["number_of_fractions_planned"]=integer(g.NumberOfFractionsPlanned,"NumberOfFractionsPlanned")
        for bnum,ref in refs.items():
            mu=num(ref.get("BeamMeterset"),"BeamMeterset",optional=True)
            row["referenced_beams"].append(dict(beam_number=bnum,beam_meterset=None if np.isnan(mu) else mu))
        out["fraction_groups"].append(row)
    return out

def read_beam(ds,beam_number,fraction_group_number):
    beams,groups=validate_plan(ds)
    if beam_number not in beams or fraction_group_number not in groups:
        raise ValueError("Unknown beam/fraction group number")
    b=beams[beam_number]
    fg=groups[fraction_group_number]
    refs=indexed(fg.get("ReferencedBeamSequence",[]),"ReferencedBeamNumber")
    if beam_number not in refs:raise ValueError("Beam not referenced by this fraction group")
    if b.get("RadiationType")!="PHOTON":raise ValueError("Only conventional photon beams supported")
    if b.get("TreatmentDeliveryType","TREATMENT") not in ("TREATMENT","CONTINUATION"):
        raise ValueError("Non-treatment beam not supported")
    if b.get("PrimaryDosimeterUnit")!="MU":raise ValueError("Explicit PrimaryDosimeterUnit=MU required")
    if str(b.get("EnhancedRTBeamLimitingDeviceDefinitionFlag","NO"))!="NO":
        raise ValueError("Enhanced beam limiting devices are not supported")
    if b.get("EnhancedRTBeamLimitingDeviceSequence"):
        raise ValueError("Enhanced beam limiting device geometry is not supported")
    beam_mu=num(refs[beam_number].get("BeamMeterset"),"BeamMeterset")
    if beam_mu<=0:raise ValueError("Positive beam meterset required")
    final=num(b.get("FinalCumulativeMetersetWeight"),"FinalCumulativeMetersetWeight")
    if final<=0:raise ValueError("Positive FinalCumulativeMetersetWeight required")
    cp=list(b.get("ControlPointSequence",[]))
    n=integer(b.get("NumberOfControlPoints"),"NumberOfControlPoints")
    if n!=len(cp) or n<2:raise ValueError("Invalid control point count")
    ids=np.array([integer(p.get("ControlPointIndex"),"ControlPointIndex") for p in cp])
    if not np.array_equal(ids,np.arange(n)):raise ValueError("ControlPointIndex must be contiguous and start at zero")
    weights=np.array([num(p.get("CumulativeMetersetWeight"),"CumulativeMetersetWeight") for p in cp])
    tol=max(1e-10,abs(final)*1e-9)
    if abs(weights[0])>tol or abs(weights[-1]-final)>tol or np.any(np.diff(weights)<0):
        raise ValueError("Cumulative meterset weights must begin at 0, end at declared final weight, and not decrease")
    if np.any(weights<0) or np.any(weights>final+tol):raise ValueError("Cumulative meterset weight outside range")
    cumulative=beam_mu*weights/final
    a=dict(control_point_index=ids.astype(np.int64),cumulative_meterset_weight=weights,
           normalized_meterset=weights/final,cumulative_mu=cumulative,
           interval_start_cp=ids[:-1],interval_end_cp=ids[1:],interval_mu=np.diff(cumulative))
    warnings=[]
    for key,tag in SCALARS.items():
        values=[];present=[];current=np.nan
        for item in cp:
            has=tag in item
            if has:current=num(item.get(tag),tag,optional=True)
            values.append(current);present.append(has)
        a[key]=np.array(values,dtype=float);a[key+"_explicit"]=np.array(present,dtype=bool)
        if (key in ("gantry_deg","collimator_deg") and not np.isfinite(a[key]).all()):
            raise ValueError(f"{tag} missing or unknown")
        if not present[0] and any(present):warnings.append(f"{tag} first appears after CP0; earlier values are unknown.")
    for key,tag in DIRECTIONS.items():
        vals=[];present=[];current=""
        for item in cp:
            has=tag in item
            if has:current=str(item.get(tag) or "")
            if current not in ("","CW","CC","NONE"):raise ValueError(f"Unsupported {tag} value")
            vals.append(current);present.append(has)
        a[key]=np.asarray(vals,dtype="<U4");a[key+"_explicit"]=np.array(present,dtype=bool)
    for name in ("gantry","collimator"):
        if not a[name+"_direction"][0]:
            warnings.append(f"{name} rotation direction is missing at CP0; do not infer delivery direction.")
    v=np.full(3,np.nan);xyz=[];present=[]
    for item in cp:
        has="IsocenterPosition" in item
        if has:v=vector(item.get("IsocenterPosition"),3,"IsocenterPosition",optional=True)
        xyz.append(v.copy());present.append(has)
    a["isocenter_patient_mm"]=np.stack(xyz);a["isocenter_patient_mm_explicit"]=np.array(present,bool)
    devices={}
    for d in b.get("BeamLimitingDeviceSequence",[]):
        k=str(d.get("RTBeamLimitingDeviceType",""))
        if k not in DEVICES:raise ValueError(f"Unsupported beam limiting device type {k!r}")
        if k in devices:raise ValueError(f"Duplicate device {k}")
        pairs=integer(d.get("NumberOfLeafJawPairs"),"NumberOfLeafJawPairs")
        if pairs<=0 or (not k.startswith("MLC") and pairs!=1):raise ValueError(f"Invalid pair count for {k}")
        bounds=None
        if k.startswith("MLC"):
            bounds=vector(d.get("LeafPositionBoundaries"),pairs+1,"LeafPositionBoundaries")
            if np.any(np.diff(bounds)<=0):raise ValueError("Non-increasing MLC boundaries")
            a[f"device_{k}_boundaries_mm"]=bounds
        dist=num(d.get("SourceToBeamLimitingDeviceDistance"),"SourceToBeamLimitingDeviceDistance",optional=True)
        devices[k]={"type":k,"pair_count":pairs,"position_order":"IEC subscript order, bank 1 then bank 2",
                    "source_to_device_distance_mm":float(dist) if np.isfinite(dist) else None}
    if not devices:raise ValueError("No conventional beam limiting devices")
    current={};all_pos={k:[] for k in devices};all_present={k:[] for k in devices}
    for i,item in enumerate(cp):
        seen=set()
        for d in item.get("BeamLimitingDevicePositionSequence",[]):
            k=str(d.get("RTBeamLimitingDeviceType",""))
            if k not in devices or k in seen:raise ValueError(f"Unknown or repeated device {k} at CP {i}")
            current[k]=vector(d.get("LeafJawPositions"),2*devices[k]["pair_count"],"LeafJawPositions")
            seen.add(k)
        if i==0 and set(current)!=set(devices):raise ValueError("First control point must contain all declared device positions")
        for k in devices:
            all_pos[k].append(current[k].copy());all_present[k].append(k in seen)
    for k in devices:
        a[f"device_{k}_positions_mm"]=np.stack(all_pos[k])
        a[f"device_{k}_explicit"]=np.array(all_present[k],dtype=bool)
    modifiers={}
    for tag in ("NumberOfWedges","NumberOfCompensators","NumberOfBlocks","NumberOfBoli"):
        v=b.get(tag)
        if v is not None and v!="":
            count=integer(v,tag)
            modifiers[tag]=count
            if count: warnings.append(f"{tag}={count}; modifier geometry is not modeled by this reader.")
    if b.get("ApplicatorSequence"):warnings.append("Applicator accessories present; not modeled.")
    sad=num(b.get("SourceAxisDistance"),"SourceAxisDistance",optional=True)
    if not np.isfinite(a["energy_nominal_mev"]).all():warnings.append("Nominal beam energy unknown at some control points.")
    s=dict(schema=SCHEMA,beam_number=beam_number,fraction_group_number=fraction_group_number,
           beam_type=str(b.get("BeamType","")),radiation_type="PHOTON",primary_dosimeter_unit="MU",
           source_axis_distance_mm=float(sad) if np.isfinite(sad) else None,
           control_point_count=n,beam_mu_per_fraction=beam_mu,final_cumulative_meterset_weight=final,
           total_interval_mu=float(a["interval_mu"].sum()),positive_mu_intervals=int(np.count_nonzero(a["interval_mu"]>0)),
           zero_mu_intervals=int(np.count_nonzero(a["interval_mu"]==0)),devices=list(devices.values()),modifiers=modifiers,
           coordinate_policy="Raw DICOM IEC beam-limiting device positions, angles and patient isocenter; no log-to-IEC mapping",
           meterset_policy="BeamMeterset times CumulativeMetersetWeight / FinalCumulativeMetersetWeight; unrounded, no machine resolution assumption",
           inheritance_policy="Absent attributes and device items carry forward known previous values; explicit empty scalar means unknown; never impute zeros",
           source_isocenter_in_patient_coordinates=True,warning_policy="Research extraction only; no RTPLAN generated or modified",
           warnings=warnings)
    return a,s

def csv_points(path,a,s):
    scalar=[k for k in SCALARS if np.isfinite(a[k]).any()]
    direction=[k for k in DIRECTIONS if np.any(a[k]!="")]
    devkeys=[f"device_{d['type']}_positions_mm" for d in s["devices"]]
    columns=["control_point_index","cumulative_meterset_weight","normalized_meterset","cumulative_mu",*scalar,*direction,
             "isocenter_x_mm","isocenter_y_mm","isocenter_z_mm"]
    for d in s["devices"]:
        for bank in (1,2):
            for leaf in range(1,d["pair_count"]+1):
                columns.append(f"{d['type']}_{bank}_{leaf:03d}_mm")
    def value(x):return "" if isinstance(x,(float,np.floating)) and not np.isfinite(x) else x
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f);w.writerow(columns)
        for i in range(s["control_point_count"]):
            w.writerow([value(a[k][i]) for k in columns[:4+len(scalar)+len(direction)]]+
                       [value(x) for x in a["isocenter_patient_mm"][i]]+
                       [x for k in devkeys for x in a[k][i]])

def plot_beam(out,a,s):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cp=a["control_point_index"]
    fig,axs=plt.subplots(3,1,figsize=(10,7),layout="constrained",sharex=True)
    axs[0].plot(cp,a["cumulative_mu"],marker=".",markersize=2);axs[0].set_ylabel("Cumulative MU")
    axs[1].plot(cp,a["gantry_deg"],label="Gantry");axs[1].plot(cp,a["collimator_deg"],label="Collimator")
    axs[1].legend();axs[1].set_ylabel("Raw IEC angle (deg)")
    axs[2].bar(cp[:-1],a["interval_mu"],width=.8);axs[2].set(xlabel="Control point index",ylabel="Following interval MU")
    for ax in axs:ax.grid(alpha=.2)
    fig.suptitle(f"RTPLAN beam {s['beam_number']} | fraction group {s['fraction_group_number']} — planned geometry only")
    fig.savefig(out/"plan_timeline.png",dpi=140);plt.close(fig)

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan",required=True,type=Path)
    p.add_argument("--list",action="store_true",help="Print numeric beam/fraction group inventory only")
    p.add_argument("--out",type=Path)
    p.add_argument("--beam-number",type=int)
    p.add_argument("--fraction-group",type=int)
    p.add_argument("--no-plots",action="store_true")
    args=p.parse_args(argv)
    if not args.list and args.out is None:p.error("--out required unless --list")
    try:
        ds=pydicom.dcmread(args.plan.expanduser(),stop_before_pixels=True)
        inv=inventory(ds)
        if args.list:
            print(json.dumps(inv,indent=2,allow_nan=False));return 0
        beams,groups=validate_plan(ds)
        fg=args.fraction_group
        if fg is None:
            if len(groups)!=1:raise ValueError("Multiple fraction groups; use --list and choose --fraction-group")
            fg=next(iter(groups))
        if fg not in groups:raise ValueError("Unknown fraction group")
        refs=indexed(groups[fg].get("ReferencedBeamSequence",[]),"ReferencedBeamNumber")
        chosen=[args.beam_number] if args.beam_number is not None else list(refs)
        if not chosen:raise ValueError("No referenced beams")
        out=args.out.expanduser().absolute()
        if out.exists():raise ValueError("Output directory exists; choose a new --out")
        out.parent.mkdir(parents=True,exist_ok=True)
        stage=Path(tempfile.mkdtemp(prefix=".rtplan-",dir=out.parent))
        exported=[];skipped=[]
        try:
            for bn in chosen:
                # Never silently skip a requested treatment beam with unsupported geometry.
                b=beams.get(bn)
                if b is None:raise ValueError(f"Referenced beam {bn} absent")
                if args.beam_number is None and b.get("TreatmentDeliveryType","TREATMENT") not in ("TREATMENT","CONTINUATION"):
                    skipped.append({"beam_number":bn,"reason":"non-treatment beam"});continue
                a,s=read_beam(ds,bn,fg)
                sub=stage/f"beam_{bn:04d}";sub.mkdir()
                np.savez_compressed(sub/"plan.npz",**a)
                csv_points(sub/"control_points.csv",a,s)
                if not args.no_plots:plot_beam(sub,a,s)
                (sub/"beam_summary.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n",encoding="utf-8")
                exported.append(s)
            if not exported:raise ValueError("No treatment beams exported")
            (stage/"rtplan_summary.json").write_text(json.dumps({**inv,"selected_fraction_group":fg,
                "exported_beams":exported,"skipped_beams":skipped},indent=2,allow_nan=False)+"\n")
            if out.exists():raise FileExistsError(out)
            stage.rename(out)
        except BaseException:
            shutil.rmtree(stage,ignore_errors=True);raise
        for s in exported:
            print(f"Beam {s['beam_number']}: {s['control_point_count']} CPs | {s['beam_mu_per_fraction']:.6f} MU | devices: "+", ".join(d["type"] for d in s["devices"]))
            for w in s["warnings"]:print("WARNING:",w)
        print("Exported:",out)
    except (ValueError,KeyError,TypeError,OSError,AttributeError,pydicom.errors.InvalidDicomError) as exc:
        p.exit(1,f"RTPLAN extraction failed: {exc}\n")
    return 0

if __name__=="__main__":raise SystemExit(main())
