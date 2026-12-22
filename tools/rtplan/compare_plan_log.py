#!/usr/bin/env python3
"""Rank candidate native-log to DICOM coordinate mappings; never apply them."""
from __future__ import annotations
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import shutil
import tempfile
import numpy as np

def checked(a,key,shape=None):
    v=np.asarray(a[key],dtype=float)
    if not np.isfinite(v).all() or (shape is not None and v.shape!=shape):
        raise ValueError(f"Invalid {key}")
    return v

def align(pmu,lmu,mode="normalized"):
    """At unique plan CP metersets, interpolate log-expected geometry in MU.
    Exclude repeated plan weights and exact log plateaus, including ambiguous endpoints.
    """
    pmu=np.asarray(pmu,float); lmu=np.asarray(lmu,float)
    for k,a in (("plan",pmu),("log",lmu)):
        if a.ndim!=1 or len(a)<2 or not np.isfinite(a).all() or np.any(np.diff(a)<0) or abs(a[0])>1e-6 or a[-1]<=0:
            raise ValueError(f"{k}: invalid cumulative MU")
    if mode=="normalized":
        x=pmu/pmu[-1];y=lmu/lmu[-1]
    elif mode=="absolute":
        x=pmu;y=lmu
    else:raise ValueError("Unknown MU alignment mode")
    ids=[];left=[];right=[];frac=[];skipped={"repeated_plan_weight":0,"log_plateau_at_target":0,"outside_log_range":0}
    for i,t in enumerate(x):
        # repeated control points at same meterset may encode non-irradiating motion
        if (i>0 and x[i-1]==t) or (i+1<len(x) and x[i+1]==t):
            skipped["repeated_plan_weight"]+=1;continue
        if t<y[0] or t>y[-1]:
            skipped["outside_log_range"]+=1;continue
        j=int(np.searchsorted(y,t,side="left"))
        z=int(np.searchsorted(y,t,side="right"))
        if z-j>1:
            skipped["log_plateau_at_target"]+=1;continue
        if z-j==1:l=r=j;f=0.
        else:
            l,r=j-1,j
            if l<0 or r>=len(y) or y[r]<=y[l]:raise ValueError("Bad log bracket")
            f=float((t-y[l])/(y[r]-y[l]))
        ids.append(i);left.append(l);right.append(r);frac.append(f)
    if not ids:raise ValueError("No unambiguous matching control points by MU")
    return np.asarray(ids,int),np.asarray(left,int),np.asarray(right,int),np.asarray(frac),skipped

def interp(arr,l,r,f,angle=False):
    arr=np.asarray(arr,float)
    f=f.reshape((-1,)+(1,)*(arr.ndim-1))
    first,second=arr[l],arr[r]
    if angle:
        delta=(second-first+180.)%360.-180.
        if np.any(np.isclose(np.abs(delta),180.,atol=1e-7,rtol=0)):
            raise ValueError("Ambiguous 180-degree log angle interpolation")
        return (first+f*delta)%360.
    return (1-f)*first+f*second

def metrics(actual,reference,angular=False):
    e=actual-reference
    if angular:e=(e+180.)%360.-180.
    return dict(rms=float(np.sqrt(np.mean(e*e))),max_abs=float(np.max(np.abs(e))),mean_signed=float(np.mean(e)),
                compared_values=int(e.size))

def mlc_rank(native,target):
    if native.ndim!=2 or native.shape!=target.shape or native.shape[1]%2:raise ValueError("Incompatible MLC arrays")
    n=native.shape[1]//2;banks=(native[:,:n],native[:,n:])
    rows=[]
    for swap,reverse,s1,s2 in itertools.product((False,True),(False,True),(-1,1),(-1,1)):
        a,b=(banks[1],banks[0]) if swap else banks
        if reverse:a,b=a[:,::-1],b[:,::-1]
        scores=metrics(np.column_stack((s1*a,s2*b)),target)
        rows.append(dict(axis="MLCX",units="mm",mapping=dict(dicom_bank1_log_bank=2 if swap else 1,
            dicom_bank2_log_bank=1 if swap else 2,reverse_pairs_in_both_banks=reverse,bank1_sign=s1,bank2_sign=s2),**scores))
    return sorted(rows,key=lambda x:x["rms"])

def jaw_rank(native,target,axis):
    rows=[]
    for swap,s1,s2 in itertools.product((False,True),(-1,1),(-1,1)):
        x=native[:,::-1] if swap else native
        rows.append(dict(axis=axis,units="mm",mapping=dict(swap=swap,first_sign=s1,second_sign=s2),
                         **metrics(x*np.array([s1,s2]),target)))
    return sorted(rows,key=lambda x:x["rms"])

def angle_rank(native,target,axis):
    rows=[]
    for sign,offset in itertools.product((-1,1),(0,90,180,270)):
        rows.append(dict(axis=axis,units="deg",mapping=dict(sign=sign,offset_deg=offset),
                         **metrics((sign*native+offset)%360,target,True)))
    return sorted(rows,key=lambda x:x["rms"])

def compare(plan,log,plan_meta,log_meta,mode="normalized"):
    if plan_meta.get("schema")!="dosimetry.rtplan.v1" or log_meta.get("schema")!="dosimetry.trajectory.v1":
        raise ValueError("Expected beam plan.npz and original parser trajectory.npz with their respective JSON files")
    pmu=checked(plan,"cumulative_mu");lmu=checked(log,"mu_expected")
    i,l,r,f,skipped=align(pmu,lmu,mode)
    pcount,lcount=len(pmu),len(lmu)
    if not np.array_equal(plan["control_point_index"],np.arange(pcount)):raise ValueError("Invalid plan CP indices")
    if not np.array_equal(log["snapshot"],np.arange(lcount)):raise ValueError("Invalid log snapshot indices")
    if log_meta.get("truncated") is not False:raise ValueError("Truncated log cannot be aligned")
    warnings=["Candidate rankings do not establish a validated transform or a matched beam. Use an authorized known, asymmetric test delivery and independent measurements.",
              "Only log-expected geometry is used to rank mappings. MU interpolation of log snapshots is a diagnostic assumption; no delivered dose or RTPLAN file is generated."]
    ratio=float(lmu[-1]/pmu[-1])
    if abs(ratio-1)>0.01:warnings.append("Log-expected and plan final MU differ by over 1%; verify beam selection before interpreting scores. This is a diagnostic flag, not a QA tolerance.")
    if len(i)<3:warnings.append("Fewer than 3 aligned CPs; mapping ranking is poorly constrained.")
    rankings={}
    for name in ("gantry_deg","collimator_deg","couch_rotation_deg"):
        if name not in plan or name+"_expected" not in log:continue
        p=np.asarray(plan[name],float)
        if p.shape!=(pcount,) or not np.isfinite(p[i]).all():
            warnings.append(f"{name}: unknown DICOM positions; skipped.");continue
        v=interp(checked(log,name+"_expected",(lcount,)),l,r,f,angle=True)
        rankings[name]=angle_rank(v,p[i],name)
    for axis in ("X","Y"):
        keys=[f"device_{k}_positions_mm" for k in (axis,"ASYM"+axis) if f"device_{k}_positions_mm" in plan]
        if len(keys)!=1:
            warnings.append(f"{axis} jaws: missing or ambiguous DICOM device; skipped.");continue
        p=checked(plan,keys[0],(pcount,2))[i]
        lv=np.column_stack([checked(log,f"jaw_{axis.lower()}{b}_mm_expected",(lcount,)) for b in (1,2)])
        rankings[axis]=jaw_rank(interp(lv,l,r,f),p,axis)
    k="device_MLCX_positions_mm"
    if k in plan and "device_MLCY_positions_mm" not in plan:
        p=checked(plan,k)
        v=checked(log,"mlc_expected_mm")
        if p.ndim!=2 or v.ndim!=2 or p.shape[0]!=pcount or v.shape[0]!=lcount or p.shape[1]!=v.shape[1] or p.shape[1]%2:
            warnings.append("MLCX pair count incompatible with log; skipped.")
        elif not np.array_equal(log["leaf_ids"],np.arange(1,v.shape[1]+1)):
            raise ValueError("Unexpected log leaf ID order")
        else:
            rankings["MLCX"]=mlc_rank(interp(v,l,r,f),p[i])
    else:warnings.append("Exactly one MLCX device required for MLC ranking; skipped.")
    if not rankings:raise ValueError("No common axes for candidate comparison")
    # Geometry consistency check, not a coordinate transform.
    boundary=None
    if "device_MLCX_boundaries_mm" in plan:
        bounds=checked(plan,"device_MLCX_boundaries_mm")
        model=log_meta.get("mlc_model_code")
        nominal={2:[10.]*10+[5.]*40+[10.]*10,3:[5.]*14+[2.5]*32+[5.]*14}.get(model)
        if nominal is not None and bounds.shape==(61,):
            boundary=dict(dicom_pair_width_range_mm=[float(np.diff(bounds).min()),float(np.diff(bounds).max())],
                max_abs_width_difference_from_nominal_log_model_mm=float(np.max(np.abs(np.diff(bounds)-np.asarray(nominal)))),
                note="Nominal widths alone cannot determine bank orientation.")
    summary=dict(schema="dosimetry.plan_log_mapping_diagnostic.v1",plan_beam_number=plan_meta["beam_number"],
        plan_fraction_group_number=plan_meta["fraction_group_number"],log_version=log_meta.get("log_version"),
        log_axis_scale_code=log_meta.get("axis_scale_code"),coordinate_mapping_verified=False,
        alignment_mode=mode,plan_control_points=pcount,matched_control_points=len(i),skipped=skipped,
        planned_mu=float(pmu[-1]),expected_log_mu=float(lmu[-1]),expected_log_mu_relative_difference=float(ratio-1),
        geometry_width_check=boundary,
        ranking_policy="All enumerated candidate sign/order/angle-offset mappings ranked by RMS against DICOM CP geometry. No candidate is applied or declared correct.",
        warnings=warnings,best_candidates={axis:{"best":rows[0],"runner_up":rows[1],"rms_gap":rows[1]["rms"]-rows[0]["rms"]} for axis,rows in rankings.items()},
        candidate_rankings=rankings)
    return summary,dict(cp=i,plan_mu=pmu[i],log_left=l,log_right=r,log_fraction=f,
                       interpolated_log_mu=(1-f)*lmu[l]+f*lmu[r])

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--plan-data",type=Path,required=True,help="Selected beam's plan.npz")
    p.add_argument("--trajectory",type=Path,required=True,help="Matching beam's trajectory.npz")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--alignment",choices=("normalized","absolute"),default="normalized")
    args=p.parse_args(argv)
    try:
        pp=args.plan_data.expanduser();lp=args.trajectory.expanduser()
        pm=json.loads(pp.with_name("beam_summary.json").read_text());lm=json.loads(lp.with_name("summary.json").read_text())
        with np.load(pp,allow_pickle=False) as f:plan={k:f[k] for k in f.files}
        with np.load(lp,allow_pickle=False) as f:log={k:f[k] for k in f.files}
        summary,a=compare(plan,log,pm,lm,args.alignment)
        out=args.out.expanduser().absolute()
        if out.exists():raise ValueError("Output directory exists")
        out.parent.mkdir(parents=True,exist_ok=True)
        stage=Path(tempfile.mkdtemp(prefix=".mapping-",dir=out.parent))
        try:
            (stage/"mapping_summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
            with (stage/"aligned_control_points.csv").open("w",newline="") as f:
                w=csv.writer(f);w.writerow(a.keys());w.writerows(zip(*a.values()))
            with (stage/"mapping_candidates.csv").open("w",newline="") as f:
                w=csv.writer(f);w.writerow(["axis","rank","units","rms","max_abs","mean_signed","compared_values","mapping"])
                for axis,rows in summary["candidate_rankings"].items():
                    for rank,row in enumerate(rows,1):
                        w.writerow([axis,rank,row["units"],row["rms"],row["max_abs"],row["mean_signed"],row["compared_values"],json.dumps(row["mapping"])])
            if out.exists():raise FileExistsError(out)
            stage.rename(out)
        except BaseException:shutil.rmtree(stage,ignore_errors=True);raise
        print(f"Aligned {summary['matched_control_points']}/{summary['plan_control_points']} planned CPs by {args.alignment} MU")
        for axis,rows in summary["candidate_rankings"].items():
            print(f"{axis}: best RMS {rows[0]['rms']:.6g} {rows[0]['units']} | runner-up {rows[1]['rms']:.6g}")
        for w in summary["warnings"]:print("WARNING:",w)
        print("Exported:",out)
    except (ValueError,KeyError,OSError,TypeError) as e:p.exit(1,f"Comparison failed: {e}\n")
    return 0

if __name__=="__main__":raise SystemExit(main())
