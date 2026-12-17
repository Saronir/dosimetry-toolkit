#!/usr/bin/env python3
"""Preserve dynamic log geometry, MU intervals, and native aperture state samples."""
from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile
import numpy as np

SCHEMA = "dosimetry.dynamic_delivery.v1"
REQUIRED = ("gantry_deg", "collimator_deg", "couch_rotation_deg",
            "couch_vertical_mm", "couch_longitudinal_mm", "couch_lateral_mm",
            "jaw_x1_mm", "jaw_x2_mm", "jaw_y1_mm", "jaw_y2_mm",
            "mu", "beam_hold", "control_point", "carriage_a_mm", "carriage_b_mm")
OPTIONAL = ("couch_pitch_deg", "couch_roll_deg")
CIRCULAR = {"gantry_deg","collimator_deg","couch_rotation_deg"}
KINDS = ("actual","expected")
EPS = 1e-6


def finite(data, key, shape):
    a = np.asarray(data[key],dtype=np.float64)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"Invalid {key}; expected finite array {shape}, got {a.shape}")
    return a


def angular_delta(a,b):
    """Shortest signed arc from a to b, degrees. Exactly 180 is ambiguous."""
    return (b-a+180.)%360.-180.


def unwrap(a):
    return np.r_[a[0],a[0]+np.cumsum(angular_delta(a[:-1],a[1:]))]


def pair_edges(model):
    if model == 2:
        widths = [10.]*10+[5.]*40+[10.]*10
    elif model == 3:
        widths = [5.]*14+[2.5]*32+[5.]*14
    else:
        raise ValueError("Only MLC model 2 and 3 (120 leaves) are supported")
    return np.r_[0.,np.cumsum(widths)]-sum(widths)/2


def group_intervals(cp, mode):
    """Contiguous runs of the reference CP at the *left* endpoint.
    No inference of physical times at CP transitions or RTPLAN linkage.
    """
    label = np.floor(cp) if mode=="floor" else cp.copy()
    left = label[:-1]
    change = np.r_[True,left[1:]!=left[:-1]]
    ids = np.cumsum(change).astype(np.int64)-1
    return ids,left,label[1:]!=left


def prepare(data,meta,cp_mode="floor",allow_unverified_scale3=False):
    if meta.get("schema") != "dosimetry.trajectory.v1":
        raise ValueError("Expected trajectory parser schema dosimetry.trajectory.v1")
    if meta.get("truncated") is not False:
        raise ValueError("Truncated or unknown completeness")
    scale=meta.get("axis_scale_code")
    experimental=scale==3 and meta.get("log_version")==5.0 and allow_unverified_scale3
    if scale not in (1,2) and not experimental:
        raise ValueError(f"Unknown axis scale {scale!r}; v5.0/code 3 requires --allow-unverified-scale3")
    if cp_mode not in ("floor","exact"):
        raise ValueError("Invalid CP grouping mode")
    n=int(meta["snapshot_count"])
    if n<2 or meta.get("mlc_leaf_count")!=120:
        raise ValueError("Need at least two snapshots and 120 leaves")
    if not np.array_equal(data["leaf_ids"],np.arange(1,121)):
        raise ValueError("Unexpected leaf IDs")
    if not np.array_equal(data["snapshot"],np.arange(n)):
        raise ValueError("Unexpected snapshot indices")
    t=finite(data,"time_s",(n,))
    if np.any(np.diff(t)<=0):
        raise ValueError("Sample times must strictly increase")
    a=dict(snapshot=np.arange(n,dtype=np.int64),time_s=t,leaf_ids=np.arange(1,121,dtype=np.int32),
           leaf_pair_edges_mm=pair_edges(meta["mlc_model_code"]),
           interval_id=np.arange(n-1,dtype=np.int64),
           interval_start_snapshot=np.arange(n-1,dtype=np.int64),
           interval_end_snapshot=np.arange(1,n,dtype=np.int64),
           interval_t0_s=t[:-1],interval_t1_s=t[1:])
    warnings=[]
    if experimental:
        warnings.append("EXPERIMENTAL v5.0/code 3: native signed aperture mapping assumed, not independently validated.")
    scalar=list(REQUIRED)
    for k in OPTIONAL:
        present=[k+"_"+kind in data for kind in KINDS]
        if all(present): scalar.append(k)
        elif any(present): raise ValueError(f"Missing counterpart for optional axis {k}")
    accounting={}
    for kind in KINDS:
        for k in scalar:
            a[k+"_"+kind]=finite(data,k+"_"+kind,(n,))
            if k in CIRCULAR:
                a[k+"_unwrapped_"+kind]=unwrap(a[k+"_"+kind])
        a["mlc_"+kind+"_mm"]=finite(data,"mlc_"+kind+"_mm",(n,120))
        mu=a["mu_"+kind]
        if abs(mu[0])>EPS:
            raise ValueError(f"{kind}: initial MU is nonzero; prior delivery not observed")
        signed=np.diff(mu)
        original=np.asarray(data["delta_mu_"+kind],dtype=float)
        if original.shape!=(n,) or not np.isnan(original[0]) or not np.allclose(original[1:],signed,rtol=1e-9,atol=1e-10):
            raise ValueError(f"{kind}: inconsistent delta MU")
        if np.any(signed < -EPS):
            raise ValueError(f"{kind}: cumulative MU decrease; split/reset log before sampling")
        w=np.maximum(signed,0.)
        total=float(w.sum())
        a["interval_signed_delta_mu_"+kind]=signed
        a["interval_mu_"+kind]=w
        a["interval_probability_"+kind]=w/total if total>0 else np.zeros_like(w)
        hold=a["beam_hold_"+kind]
        hold_touch=(hold[:-1]!=0)|(hold[1:]!=0)
        a["interval_hold_touch_"+kind]=hold_touch
        cp=a["control_point_"+kind]
        a["interval_cp_start_"+kind]=cp[:-1]
        a["interval_cp_end_"+kind]=cp[1:]
        a["interval_cp_change_"+kind]=cp[:-1]!=cp[1:]
        amb=np.zeros(n-1,bool)
        for k in CIRCULAR:
            d=angular_delta(a[k+"_"+kind][:-1],a[k+"_"+kind][1:])
            amb |= np.isclose(np.abs(d),180.,rtol=0,atol=1e-7)
        a["interval_ambiguous_angle_"+kind]=amb
        if np.any(amb & (w>0)):
            warnings.append(f"{kind}: positive-MU interval has ambiguous 180-degree rotation. Sampling refuses this trajectory.")
        if np.any(signed<0):
            warnings.append(f"{kind}: tiny negative MU increments clipped and accounted for.")
        if total==0:
            warnings.append(f"{kind}: no positive observed MU; playback available, state sampling unavailable.")
        accounting[kind]=dict(mu_start=float(mu[0]),mu_end=float(mu[-1]),positive_mu=total,
             signed_mu=float(signed.sum()),tiny_negative_mu_removed=float(-np.minimum(signed,0.).sum()),
             positive_intervals=int(np.sum(w>0)),zero_weight_intervals=int(np.sum(w==0)),
             positive_mu_touching_nonzero_hold=float(w[hold_touch].sum()),
             positive_mu_in_ambiguous_angle_intervals=float(w[amb].sum()),
             positive_mu_crossing_raw_cp_label=float(w[a["interval_cp_change_"+kind]].sum()))
    cp=a["control_point_expected"]
    ids,labels,transition=group_intervals(cp,cp_mode)
    a["interval_segment_id"]=ids
    a["interval_reference_cp_bin"]=labels
    a["interval_reference_bin_change"]=transition
    if np.any(cp!=np.floor(cp)):
        warnings.append(f"Fractional reference CP labels present; {cp_mode} grouping is a heuristic, not RTPLAN linkage.")
    if np.any(np.diff(cp)<0):
        warnings.append("Reference CP decreases; repeated labels remain separate contiguous segments.")
    summary=dict(schema=SCHEMA,source_schema=meta["schema"],source_log_version=meta.get("log_version"),
                 mlc_model_code=meta["mlc_model_code"],axis_scale_code=scale,
                 axis_scale_documented=scale in (1,2),axis_scale_verified=False,
                 experimental_scale3_override=experimental,
                 snapshot_count=n,interval_count=n-1,segment_count=int(ids[-1])+1,
                 nominal_span_s=float(t[-1]-t[0]),scalar_axes=scalar,
                 interval_policy="All consecutive snapshot pairs retained; first sample has no prior interval.",
                 cp_grouping=dict(reference="log-expected",mode=cp_mode,
                    assignment="reference left-endpoint CP bin, contiguous runs; boundary intervals stay with starting bin",
                    actual_expected_common_reference=True,
                    reference_bin_transition_intervals=int(transition.sum()),
                    actual_expected_raw_cp_start_mismatch_intervals=int(np.sum(a["interval_cp_start_actual"]!=a["interval_cp_start_expected"]))),
                 angle_policy="native degrees; shortest signed local arcs; unwrapped series continuous by assumption; no patient IEC transformation",
                 sampling_policy="draw interval by positive delta MU, then uniform fraction within interval; interpolate geometry linearly; CP labels not interpolated",
                 units="mm and degrees in native log conventions; MU is an observed machine monitor quantity, not particle count or dose",
                 warnings=warnings,**accounting)
    return a,summary


def segments(a):
    ids=a["interval_segment_id"]
    starts=np.flatnonzero(np.r_[True,np.diff(ids)!=0])
    ends=np.r_[starts[1:]-1,len(ids)-1]
    for i,j in zip(starts,ends):
        row=dict(segment_id=int(ids[i]),reference_cp_bin=float(a["interval_reference_cp_bin"][i]),
                 first_interval=int(i),last_interval=int(j),first_snapshot=int(i),last_snapshot=int(j+1),
                 t0_s=float(a["time_s"][i]),t1_s=float(a["time_s"][j+1]),
                 interval_count=int(j-i+1),reference_bin_transition_intervals=int(a["interval_reference_bin_change"][i:j+1].sum()))
        for kind in KINDS:
            w=a["interval_mu_"+kind][i:j+1]
            row.update({f"mu_{kind}":float(w.sum()),
                        f"positive_intervals_{kind}":int(np.count_nonzero(w)),
                        f"gantry_start_deg_{kind}":float(a["gantry_deg_"+kind][i]),
                        f"gantry_end_deg_{kind}":float(a["gantry_deg_"+kind][j+1]),
                        f"gantry_unwrapped_change_deg_{kind}":float(a["gantry_deg_unwrapped_"+kind][j+1]-a["gantry_deg_unwrapped_"+kind][i]),
                        f"collimator_start_deg_{kind}":float(a["collimator_deg_"+kind][i]),
                        f"collimator_end_deg_{kind}":float(a["collimator_deg_"+kind][j+1])})
        row["mu_difference"]=row["mu_actual"]-row["mu_expected"]
        yield row


def interpolate_states(a,indices,fractions,kind):
    """Vectorized native geometry; no RTPLAN or patient-frame interpretation."""
    if kind not in KINDS: raise ValueError("kind must be actual or expected")
    i=np.asarray(indices)
    f=np.asarray(fractions,dtype=np.float64)
    n=len(a["interval_id"])
    if i.ndim!=1 or not np.issubdtype(i.dtype,np.integer) or f.shape!=i.shape:
        raise ValueError("indices and fractions must be matching 1-D arrays")
    if np.any(i<0) or np.any(i>=n) or not np.isfinite(f).all() or np.any(f<0) or np.any(f>1):
        raise ValueError("interval IDs or fractions out of range")
    if np.any(a["interval_ambiguous_angle_"+kind][i]):
        raise ValueError("Ambiguous 180-degree angle interval cannot be interpolated")
    out=dict(interval_id=i.astype(np.int64),fraction=f,segment_id=a["interval_segment_id"][i],
             reference_cp_bin=a["interval_reference_cp_bin"][i],
             cp_start=a["interval_cp_start_"+kind][i],cp_end=a["interval_cp_end_"+kind][i],
             t_s=(1-f)*a["time_s"][i]+f*a["time_s"][i+1],
             hold_touch=a["interval_hold_touch_"+kind][i])
    for k in REQUIRED+OPTIONAL:
        if k in ("beam_hold","control_point") or k+"_"+kind not in a: continue
        v=a[k+"_"+kind]
        if k in CIRCULAR:
            vu=a[k+"_unwrapped_"+kind]
            out[k+"_unwrapped"]=(1-f)*vu[i]+f*vu[i+1]
            out[k]=(v[i]+f*angular_delta(v[i],v[i+1]))%360.
        else:
            out[k]=(1-f)*v[i]+f*v[i+1]
    leaf=a["mlc_"+kind+"_mm"]
    out["mlc_mm"]=(1-f[:,None])*leaf[i]+f[:,None]*leaf[i+1]
    # Native pylinac aperture coordinates; not physical projection or IEC mapping.
    out["aperture_left_mm"]=np.maximum(-out["mlc_mm"][:,60:],-out["jaw_x1_mm"][:,None])
    out["aperture_right_mm"]=np.minimum(out["mlc_mm"][:,:60],out["jaw_x2_mm"][:,None])
    pe=a["leaf_pair_edges_mm"]
    out["aperture_y_lower_mm"]=np.maximum(pe[None,:-1],-out["jaw_y1_mm"][:,None])
    out["aperture_y_upper_mm"]=np.minimum(pe[None,1:],out["jaw_y2_mm"][:,None])
    out["aperture_open_area_mm2"]=np.sum(np.maximum(0.,out["aperture_right_mm"]-out["aperture_left_mm"])*
                                        np.maximum(0.,out["aperture_y_upper_mm"]-out["aperture_y_lower_mm"]),axis=1)
    return out


def sample_states(a,n,kind,seed=42,segment_id=None):
    """Sample candidate *delivery states*, not transmitted particles or absolute dose."""
    if kind not in KINDS or not isinstance(n,(int,np.integer)) or n<1:
        raise ValueError("Invalid sample count or kind")
    w=np.asarray(a["interval_mu_"+kind]).copy()
    if segment_id is not None: w[a["interval_segment_id"]!=segment_id]=0.
    if np.any((w>0)&a["interval_ambiguous_angle_"+kind]):
        raise ValueError("Positive-MU angle ambiguity: verify source trajectory before sampling")
    active=np.flatnonzero(w>0)
    if not len(active): raise ValueError("No positive MU in requested delivery/segment")
    cdf=np.cumsum(w[active])
    total=float(cdf[-1])
    rng=np.random.default_rng(seed)
    i=active[np.minimum(np.searchsorted(cdf,rng.random(n)*total,side="right"),len(active)-1)]
    f=rng.random(n)
    out=interpolate_states(a,i,f,kind)
    out["state_weight_mu"]=np.full(n,total/n)
    return out


def csv_dict(path,rows):
    it=iter(rows)
    first=next(it,None)
    if first is None: raise ValueError("No rows")
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=list(first))
        writer.writeheader();writer.writerow(first);writer.writerows(it)


def intervals_rows(a):
    for i in a["interval_id"]:
        row=dict(interval_id=int(i),start_snapshot=int(i),end_snapshot=int(i+1),
                 segment_id=int(a["interval_segment_id"][i]),reference_cp_bin=float(a["interval_reference_cp_bin"][i]),
                 reference_bin_change=int(a["interval_reference_bin_change"][i]),
                 t0_s=float(a["interval_t0_s"][i]),t1_s=float(a["interval_t1_s"][i]))
        for kind in KINDS:
            for field in ("signed_delta_mu","mu","probability","cp_start","cp_end","hold_touch","ambiguous_angle"):
                val=a[f"interval_{field}_{kind}"][i]
                row[field+"_"+kind]=float(val) if field not in ("hold_touch","ambiguous_angle") else int(val)
        yield row


def playback_csv(path,a,s):
    keys=[f"{k}_{kind}" for kind in KINDS for k in s["scalar_axes"]]
    leafkeys=[f"leaf_{i:03d}_mm_{kind}" for kind in KINDS for i in range(1,121)]
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.writer(f)
        w.writerow(["snapshot","time_s",*keys,*leafkeys])
        for i in a["snapshot"]:
            w.writerow([int(i),float(a["time_s"][i]),*(a[k][i] for k in keys),
                        *a["mlc_actual_mm"][i],*a["mlc_expected_mm"][i]])


def plot_delivery(out,a,s,rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t=a["time_s"]
    fig,ax=plt.subplots(4,1,figsize=(11,9),layout="constrained")
    for kind,style in (("expected","--"),("actual","-")):
        ax[0].plot(t,a["mu_"+kind],style,label=kind)
        ax[1].plot(t,a["gantry_deg_unwrapped_"+kind],style,label=kind)
        ax[2].step(t,a["control_point_"+kind],where="post",linestyle=style,label=kind)
    ax[0].set_ylabel("Cumulative MU");ax[1].set_ylabel("Native unwrapped gantry (deg)")
    ax[2].set_ylabel("Raw CP label")
    ax[3].plot([r["segment_id"] for r in rows],[r["mu_expected"] for r in rows],"--",label="expected")
    ax[3].plot([r["segment_id"] for r in rows],[r["mu_actual"] for r in rows],"-",label="recorded")
    ax[3].set(xlabel="Contiguous segment ID",ylabel="Segment MU")
    for k in ax[:3]: k.set_xlabel("Nominal time (s)")
    for k in ax: k.grid(alpha=.25);k.legend()
    title="Dynamic delivery — native log state, not dose"
    if s["experimental_scale3_override"]: title+="\nEXPERIMENTAL scale 3 — coordinate convention unverified"
    fig.suptitle(title)
    fig.savefig(out/"delivery_timeline.png",dpi=140);plt.close(fig)


def fluence_segment(data,meta,a,segment_id,resolution,motion_step,allow_scale3):
    # optional integration uses the already validated v0.2 implementation.
    sibling=Path(__file__).resolve().parent.parent/"fluence"
    if sibling.is_dir(): sys.path.insert(0,str(sibling))
    try:
        import reconstruct_fluence as rf
    except ImportError as exc:
        raise ValueError("Segment fluence requires existing tools/fluence/reconstruct_fluence.py v0.2") from exc
    if not np.any(a["interval_segment_id"]==segment_id): raise ValueError(f"Unknown segment {segment_id}")
    if not math.isfinite(resolution) or not .1<=resolution<=5: raise ValueError("Invalid fluence resolution")
    if motion_step is None: motion_step=min(.25,resolution/2)
    if not math.isfinite(motion_step) or motion_step<=0: raise ValueError("Invalid fluence motion step")
    pe=rf.leaf_edges(meta["mlc_model_code"])
    xe,ye=rf.grid_edges(-200,200,resolution),rf.grid_edges(pe[0],pe[-1],resolution)
    arr=dict(x_edges_mm=xe,y_edges_mm=ye,leaf_pair_edges_mm=pe,right_leaf_ids=np.arange(1,61),left_leaf_ids=np.arange(61,121))
    stats=dict(segment_id=int(segment_id),resolution_mm=resolution,motion_step_mm=motion_step,axis_scale_code=meta["axis_scale_code"],
               experimental_scale3_override=bool(a is not None and meta.get("axis_scale_code")==3 and allow_scale3),
               axis_scale_verified=False,
               coordinate_convention="native log aperture axes, not patient frame; geometric diagnostic only")
    for kind in KINDS:
        g,w,info=rf.prepare(data,meta,kind,allow_unverified_scale3=allow_scale3)
        w=np.where(a["interval_segment_id"]==segment_id,w,0.)
        arr[kind],diagnostic=rf.integrate(g,w,pe,xe,ye,motion_step)
        if abs(diagnostic["spatial_conservation_error_mu_mm2"]) > max(1e-7,diagnostic["aperture_area_mu_mm2"]*1e-9):
            raise RuntimeError("Segment spatial area conservation failed")
        stats[kind]={"segment_mu":float(w.sum()),**diagnostic}
    arr["difference"]=arr["actual"]-arr["expected"]
    return arr,stats


def demo():
    """Synthetic 7-snapshot dynamic arc; no log binaries or patient data."""
    n=7
    t=np.arange(n,dtype=float)*.02
    d=dict(snapshot=np.arange(n),time_s=t,leaf_ids=np.arange(1,121))
    mu=np.array([0.,.7,1.2,1.2,2.,3.,4.])
    cp=np.array([0.,0.,1.,1.,2.,2.,3.])
    for kind in KINDS:
        for k in REQUIRED:
            v=np.zeros(n)
            if k=="gantry_deg": v=np.array([358.,359.,0.,1.,2.,3.,4.])
            elif k=="collimator_deg": v[:]=15.
            elif k.startswith("jaw_"): v[:]=50.
            elif k=="mu": v=mu.copy()
            elif k=="control_point": v=cp.copy()
            elif k=="beam_hold": v=np.array([0.,0.,0.,2.,0.,0.,0.])
            d[k+"_"+kind]=v
        leaf=np.zeros((n,120))
        leaf[:,20:40]=np.linspace(12,18,n)[:,None]+(.04 if kind=="actual" else 0.)
        leaf[:,80:100]=20.
        d["mlc_"+kind+"_mm"]=leaf
        d["delta_mu_"+kind]=np.r_[np.nan,np.diff(d["mu_"+kind])]
    meta=dict(schema="dosimetry.trajectory.v1",snapshot_count=n,mlc_leaf_count=120,
              mlc_model_code=3,axis_scale_code=1,truncated=False,log_version=2.1)
    return d,meta


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--trajectory",type=Path);g.add_argument("--demo",action="store_true")
    p.add_argument("--metadata",type=Path)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--cp-mode",choices=("floor","exact"),default="floor")
    p.add_argument("--allow-unverified-scale3",action="store_true")
    p.add_argument("--playback-csv",action="store_true",help="Wide native endpoint state CSV for C++ or other consumers")
    p.add_argument("--sample-count",type=int,default=0,help="Number of MU-weighted candidate states per trajectory")
    p.add_argument("--seed",type=int,default=42)
    p.add_argument("--segment-fluence",type=int,nargs="+",help="Selected segment IDs, using existing fluence module v0.2")
    p.add_argument("--resolution-mm",type=float,default=.5)
    p.add_argument("--motion-step-mm",type=float)
    p.add_argument("--no-plots",action="store_true")
    args=p.parse_args(argv)
    out=args.out.expanduser().absolute()
    if out.exists(): p.error("Output directory exists, choose a new --out")
    if args.demo and args.metadata: p.error("--metadata is not used with --demo")
    if not 0<=args.sample_count<=100_000: p.error("--sample-count must be 0 to 100000")
    if args.seed<0: p.error("--seed must be nonnegative")
    try:
        if args.demo: data,meta=demo()
        else:
            path=args.trajectory.expanduser()
            meta=json.loads((args.metadata or path.with_name("summary.json")).expanduser().read_text())
            with np.load(path,allow_pickle=False) as f:
                data={k:f[k] for k in f.files}
        a,s=prepare(data,meta,args.cp_mode,args.allow_unverified_scale3)
        rows=list(segments(a))
        for kind in KINDS:
            if not math.isclose(sum(r["mu_"+kind] for r in rows),s[kind]["positive_mu"],rel_tol=1e-12,abs_tol=1e-9):
                raise RuntimeError("Segment MU conservation failed")
        s["source_kind"]="synthetic_demo" if args.demo else "parser_export"
        out.parent.mkdir(parents=True,exist_ok=True)
        stage=Path(tempfile.mkdtemp(prefix=".delivery-",dir=out.parent))
        try:
            np.savez_compressed(stage/"delivery.npz",**a)
            csv_dict(stage/"intervals.csv",intervals_rows(a))
            csv_dict(stage/"control_point_segments.csv",rows)
            if args.playback_csv: playback_csv(stage/"playback_frames.csv",a,s)
            if args.sample_count:
                s["sampled_states"]={}
                for kind in KINDS:
                    if s[kind]["positive_mu"]<=0 or s[kind]["positive_mu_in_ambiguous_angle_intervals"]>0:
                        s["warnings"].append(f"{kind}: requested sampling skipped; no valid positive-MU distribution.")
                        continue
                    states=sample_states(a,args.sample_count,kind,args.seed)
                    np.savez_compressed(stage/f"sampled_states_{kind}.npz",**states)
                    s["sampled_states"][kind]={"sample_count":args.sample_count,"seed":args.seed,
                       "sum_state_weight_mu":float(states["state_weight_mu"].sum()),
                       "mean_aperture_area_mm2":float(states["aperture_open_area_mm2"].mean())}
            if args.segment_fluence:
                s["segment_fluence"]=[]
                for sid in sorted(set(args.segment_fluence)):
                    fmap,info=fluence_segment(data,meta,a,sid,args.resolution_mm,args.motion_step_mm,args.allow_unverified_scale3)
                    np.savez_compressed(stage/f"segment_{sid:04d}_fluence.npz",**fmap)
                    s["segment_fluence"].append(info)
                    for kind in KINDS:
                        if info[kind]["outside_grid_area_mu_mm2"]>max(1e-7,info[kind]["aperture_area_mu_mm2"]*1e-9):
                            s["warnings"].append(f"Segment {sid} {kind}: exposure outside fluence grid.")
                    if not args.no_plots:
                        import reconstruct_fluence as rf
                        plotdir=stage/f".segment_{sid:04d}"
                        plotdir.mkdir()
                        rf.plot_map(plotdir,fmap,info)
                        (plotdir/"fluence_fractional.png").rename(stage/f"segment_{sid:04d}_fluence.png")
                        plotdir.rmdir()
            if not args.no_plots: plot_delivery(stage,a,s,rows)
            (stage/"delivery_summary.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n",encoding="utf-8")
            if out.exists(): raise FileExistsError(out)
            stage.rename(out)
        except BaseException:
            shutil.rmtree(stage,ignore_errors=True);raise
    except (ValueError,KeyError,OSError,RuntimeError,TypeError) as exc:
        p.exit(1,f"Delivery reconstruction failed: {exc}\n")
    print(f"{s['snapshot_count']:,} snapshots | {s['interval_count']:,} intervals | {s['segment_count']:,} contiguous CP segments")
    for kind in KINDS: print(f"{kind}: {s[kind]['positive_mu']:.6f} observed positive MU")
    for warning in s["warnings"]: print("WARNING:",warning)
    print("Exported:",out)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
