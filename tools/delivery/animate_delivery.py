#!/usr/bin/env python3
"""Export native delivery or mapped viewer snapshots to MP4."""
from __future__ import annotations

import argparse
import json
import hashlib
import xml.etree.ElementTree as ET
import math
import shutil
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from reconstruct_delivery import prepare, interpolate_states, demo as base_demo


def frame_schedule(times,start,end,speed,fps,max_frames=30000):
    """Uniform playback clock in nominal log time, including exact final state."""
    if not (math.isfinite(speed) and speed>0 and math.isfinite(fps) and fps>0):
        raise ValueError("Speed and FPS must be positive and finite")
    if not (math.isfinite(start) and math.isfinite(end) and times[0]<=start<end<=times[-1]):
        raise ValueError("Choose start < end within nominal sampled time span")
    raw=(end-start)*fps/speed
    if not math.isfinite(raw) or raw+2>max_frames:
        raise ValueError(f"Too many frames (limit {max_frames}); increase speed or select a shorter time range")
    n=int(math.floor(raw+1e-10))
    t=start+np.arange(n+1,dtype=float)*(speed/fps)
    if not len(t) or end-t[-1]>1e-10:
        t=np.r_[t,end]
    else:
        t[-1]=end
    if len(t)<2: t=np.array([start,end])
    idx=np.minimum(np.searchsorted(times,t,side="right")-1,len(times)-2)
    frac=np.clip((t-times[idx])/(times[idx+1]-times[idx]),0.,1.)
    return t,idx.astype(np.int64),frac


def load_delivery(path):
    with np.load(path,allow_pickle=False) as source:
        a={k:source[k] for k in source.files}
    t=np.asarray(a["time_s"])
    if t.ndim!=1 or len(t)<2 or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError("Invalid dynamic delivery time array")
    if len(a["interval_id"])!=len(t)-1 or not np.array_equal(a["leaf_ids"],np.arange(1,121)):
        raise ValueError("Invalid dynamic delivery interval or MLC metadata")
    if a["leaf_pair_edges_mm"].shape!=(61,) or np.any(np.diff(a["leaf_pair_edges_mm"])<=0):
        raise ValueError("Invalid MLC pair edges")
    return a


def load_session(path, beam_number, rp_angles=False):
    """Read the same verified, signed streams as the Qt viewer. No native transform."""
    path = Path(path)
    info = json.loads(path.read_text())
    if (info["schema"] != "dosimetry.viewer.v1" or info["clinical_use"] is not False or
            info["coordinate_mapping_verified"] is not False or
            info["profile"] != "scale3_v5_hd120_joint_experimental"):
        raise ValueError("Expected experimental HD120 viewer session")
    rows = [b for b in info["beams"] if b["number"] == beam_number]
    if len(rows) != 1:
        raise ValueError("Beam absent or duplicated in viewer session")
    spec = rows[0]
    root = path.parent / f"beam_{beam_number:04d}"

    def verify(name, sha):
        src = root / name
        if hashlib.sha256(src.read_bytes()).hexdigest() != sha:
            raise ValueError(f"Modified session file: {name}")
        return src

    xml = verify("machine.xml", spec["machine_sha256"])
    edges = np.array(ET.parse(xml).find("leaves").get("edges").split(), float)
    if edges.shape != (61,) or not np.allclose(np.diff(edges), [5]*14+[2.5]*32+[5]*14, rtol=0, atol=1e-6):
        raise ValueError("Invalid HD120 boundaries")
    a = {"leaf_pair_edges_mm": edges, "beam_number": beam_number, "rp_angles": rp_angles}
    for kind in ("expected", "actual"):
        src = verify(kind + ".csv", spec[kind]["sha256"])
        f = np.loadtxt(src, delimiter=",", skiprows=1, ndmin=2)
        if f.shape != (spec["snapshots"], 132) or len(f) < 2 or not np.isfinite(f).all():
            raise ValueError("Invalid mapped snapshot stream")
        if np.any(np.diff(f[:, 0]) <= 0) or np.any(np.diff(f[:, 1]) < 0):
            raise ValueError("Invalid mapped time or MU sequence")
        if "time_s" in a and not np.array_equal(a["time_s"], f[:, 0]):
            raise ValueError("Mismatched log snapshot times")
        if rp_angles:
            f[:, 3:5] = [spec["static_collimator_deg"], spec["static_couch_deg"]]
        a["time_s"] = f[:, 0]
        a["mu_" + kind] = f[:, 1]
        a[kind] = f
    return a


def movie_states(a, idx, frac, kind):
    if "beam_number" not in a:
        q = interpolate_states(a, idx, frac, kind)
        q["left"], q["right"] = -q["mlc_mm"][:, 60:], q["mlc_mm"][:, :60]
        return q
    rows = a[kind]
    f = rows[idx] + frac[:, None] * (rows[idx+1] - rows[idx])
    edges = a["leaf_pair_edges_mm"]
    # Adapt only the first jaw in each pair to the legacy plotter's distance fields.
    q = dict(mu=f[:, 1], gantry_deg=f[:, 2] % 360, collimator_deg=f[:, 3] % 360,
             jaw_x1_mm=-f[:, 5], jaw_x2_mm=f[:, 6], jaw_y1_mm=-f[:, 7], jaw_y2_mm=f[:, 8],
             left=f[:, 10:70], right=f[:, 70:130])
    l = q["aperture_left_mm"] = np.maximum(q["left"], f[:, 5:6])
    r = q["aperture_right_mm"] = np.minimum(q["right"], f[:, 6:7])
    b = q["aperture_y_lower_mm"] = np.maximum(edges[:-1], f[:, 7:8])
    t = q["aperture_y_upper_mm"] = np.minimum(edges[1:], f[:, 8:9])
    q["aperture_open_area_mm2"] = np.sum(np.maximum(0.,r-l)*np.maximum(0.,t-b),axis=1)
    return q


def demo_delivery():
    """Synthetic animated arc, for testing only."""
    d,m=base_demo()
    n=301;t=np.arange(n)*.02
    d["snapshot"]=np.arange(n);d["time_s"]=t
    m["snapshot_count"]=n
    pe=np.r_[0,np.cumsum([5.]*14+[2.5]*32+[5.]*14)]-110
    yc=(pe[:-1]+pe[1:])/2
    tt=t[:,None]
    center=12*np.sin(tt*.75+yc[None,:]/20)
    width=np.maximum(0.,65-1.25*np.abs(yc[None,:]))*(.72+.28*np.cos(tt*.95-yc[None,:]/35))
    cumulative=np.maximum(0.,t-np.clip(t-2.,0.,.4))
    cumulative=cumulative/cumulative[-1]*120.
    for kind in ("expected","actual"):
        for k in list(d):
            if k.endswith("_"+kind) and k not in ("mu_"+kind,"delta_mu_"+kind):
                d[k]=np.zeros(n)
        d["mu_"+kind]=cumulative.copy()
        d["delta_mu_"+kind]=np.r_[np.nan,np.diff(cumulative)]
        d["gantry_deg_"+kind]=(330+12*t)%360
        d["collimator_deg_"+kind]=15+8*np.sin(t*.7)
        d["control_point_"+kind]=t*10
        d["beam_hold_"+kind]=np.where((t>=2)&(t<2.4),2.,0.)
        d["jaw_x1_mm_"+kind]=65+3*np.sin(t)
        d["jaw_x2_mm_"+kind]=65-3*np.sin(t)
        d["jaw_y1_mm_"+kind]=45+4*np.cos(t)
        d["jaw_y2_mm_"+kind]=45-4*np.cos(t)
        right=center+width/2
        left=center-width/2
        if kind=="actual":
            right=right+.04*np.sin(tt*3+yc[None,:])
            left=left-.025*np.cos(tt*2+yc[None,:])
        d["mlc_"+kind+"_mm"]=np.column_stack((right,-left))
    return prepare(d,m)[0]


def rect_vertices(x0,x1,y0,y1):
    x0,x1,y0,y1=np.broadcast_arrays(x0,x1,y0,y1)
    x1=np.maximum(x1,x0); y1=np.maximum(y1,y0)
    return np.stack((np.stack((x0,y0),axis=-1),np.stack((x1,y0),axis=-1),
                     np.stack((x1,y1),axis=-1),np.stack((x0,y1),axis=-1)),axis=-2)


def plot_limits(a,states,full_field=False):
    pe=a["leaf_pair_edges_mm"]
    if full_field: return -200.,200.,float(pe[0]),float(pe[-1])
    lo=min(float((-v["jaw_x1_mm"]).min()) for v in states.values())
    hi=max(float(v["jaw_x2_mm"].max()) for v in states.values())
    bottom=min(float((-v["jaw_y1_mm"]).min()) for v in states.values())
    top=max(float(v["jaw_y2_mm"].max()) for v in states.values())
    xl,xr=max(-200.,lo-12),min(200.,hi+12)
    yl,yr=max(pe[0],bottom-12),min(pe[-1],top+12)
    if xr-xl<1 or yr-yl<1: return -200.,200.,float(pe[0]),float(pe[-1])
    return xl,xr,yl,yr


def render(a,out,start,end,speed=4.,fps=30,width=1280,height=720,full_field=False,synthetic=False,
           crf=20):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FFMpegWriter,writers
    from matplotlib.collections import PolyCollection
    from matplotlib.patches import Circle,Rectangle
    from matplotlib.ticker import MaxNLocator

    if not writers.is_available("ffmpeg") or not shutil.which("ffmpeg"):
        raise RuntimeError("FFmpeg unavailable; on Linux Mint install with sudo apt install ffmpeg")
    if width<960 or height<540 or width>3840 or height>2160 or width%2 or height%2:
        raise ValueError("Resolution must be even; width 960–3840, height 540–2160 (16:9 recommended)")
    if not isinstance(fps,int) or not 1<=fps<=120: raise ValueError("FPS must be an integer 1–120")
    if not 0<=crf<=40: raise ValueError("CRF must be 0–40")
    t,idx,f=frame_schedule(a["time_s"],start,end,speed,fps)
    mapped = "beam_number" in a
    states={kind:movie_states(a,idx,f,kind) for kind in ("expected","actual")}
    if not all(np.isfinite(v).all() for s in states.values() for v in s.values() if np.issubdtype(v.dtype,np.number)):
        raise ValueError("Non-finite interpolated state")
    x0,x1,y0,y1=plot_limits(a,states,full_field)
    pe=a["leaf_pair_edges_mm"]
    bg="#101722"; panel="#192432"; grid="#344454"; ink="#e5edf5"; muted="#a8bbca"
    expected="#66b9ff"; actual="#42dbc4"; jaw="#ffbc68"; leaf_a="#5a7088";leaf_b="#53677b"
    fig=plt.figure(figsize=(width/100,height/100),dpi=100,facecolor=bg)
    gs=fig.add_gridspec(2,3,left=.066,right=.965,top=.855,bottom=.105,wspace=.32,hspace=.48,
                       height_ratios=[3.3,1.15],width_ratios=[1.,1.,.78])
    fig.text(.066,.955,"Dynamic delivery | aperture playback",color=ink,fontsize=18,weight="bold",va="center")
    label="SYNTHETIC DEMO" if synthetic else "Native log coordinates · geometry unverified"
    if mapped:
        policy = "RP static angles" if a["rp_angles"] else "Mapped log angles"
        label = f"Beam {a['beam_number']} · {policy} · experimental"
    fig.text(.066,.914,f"{label} · not physical fluence or dose",color=muted,fontsize=10,va="center")
    frame_info=fig.text(.965,.955,"",color=ink,fontsize=12,ha="right",va="center")
    frame_detail=fig.text(.965,.914,"",color=muted,fontsize=10,ha="right",va="center")

    def style(ax):
        ax.set_facecolor(panel)
        ax.tick_params(colors=muted,labelsize=8)
        ax.xaxis.label.set_color(muted);ax.yaxis.label.set_color(muted)
        for sp in ax.spines.values():sp.set_color(grid)
        ax.grid(color=grid,alpha=.45,linewidth=.5)

    art={}
    for j,(kind,color) in enumerate((("expected",expected),("actual",actual))):
        ax=fig.add_subplot(gs[0,j]); style(ax)
        ax.set_xlim(x0,x1);ax.set_ylim(y0,y1);ax.set_aspect("equal",adjustable="box")
        ax.set_xlabel("MLCX x (mm)" if mapped else "Native aperture x (mm)",fontsize=9)
        if j==0:ax.set_ylabel("MLCX y (mm)" if mapped else "Native pair-axis y (mm)",fontsize=9)
        ax.xaxis.set_major_locator(MaxNLocator(5));ax.yaxis.set_major_locator(MaxNLocator(6))
        ax.set_title("Log-expected" if kind=="expected" else "Log-recorded",color=color,fontsize=12,loc="left",pad=8,weight="bold")
        left=PolyCollection([],facecolor=leaf_a,edgecolor=bg,linewidth=.35,zorder=2)
        right=PolyCollection([],facecolor=leaf_b,edgecolor=bg,linewidth=.35,zorder=2)
        opening=PolyCollection([],facecolor=color,edgecolor="none",alpha=.85,zorder=3)
        shades=PolyCollection([],facecolor=bg,edgecolor="none",alpha=.60,zorder=4)
        for collection in (left,right,opening,shades):ax.add_collection(collection)
        outline=Rectangle((0,0),0,0,fill=False,edgecolor=jaw,linewidth=1.3,linestyle="--",zorder=5)
        ax.add_patch(outline)
        info=ax.text(.015,.985,"",transform=ax.transAxes,va="top",ha="left",color=ink,
                     fontsize=8,bbox=dict(facecolor=bg,alpha=.83,edgecolor="none",pad=3),zorder=6)
        art[kind]=(left,right,opening,shades,outline,info)
    dial=fig.add_subplot(gs[0,2]); dial.set_facecolor(bg);dial.set_aspect("equal")
    dial.set_xlim(-1.31,1.31);dial.set_ylim(-1.55,1.32);dial.axis("off")
    dial.set_title("Mapped gantry angle" if mapped else "Native gantry angle",color=ink,fontsize=12,loc="left",pad=8,weight="bold")
    dial.add_patch(Circle((0,0),1.,fill=False,edgecolor=grid,linewidth=2))
    for degree in range(0,360,30):
        r=math.radians(degree);v=np.array([math.sin(r),math.cos(r)])
        dial.plot(*np.stack((v*.94,v),axis=0).T,color=muted,linewidth=.8)
        if degree%90==0:dial.text(*(v*1.15),f"{degree}°",color=muted,fontsize=9,ha="center",va="center")
    dial.plot(0,0,"o",color=muted,markersize=4,zorder=5)
    dl0,=dial.plot([],[],"--",color=expected,linewidth=2,label="Expected")
    dl1,=dial.plot([],[],"-",color=actual,linewidth=2,label="Recorded")
    gexp=dial.text(0,-1.28,"",color=expected,ha="center",va="center",fontsize=9)
    gact=dial.text(0,-1.45,"",color=actual,ha="center",va="center",fontsize=9)
    timeline=fig.add_subplot(gs[1,:]);style(timeline)
    for kind,color,linestyle in (("expected",expected,"--"),("actual",actual,"-")):
        timeline.plot(a["time_s"],a["mu_"+kind],linestyle,color=color,linewidth=1.25,label=kind)
    timeline.set_xlim(start,end)
    timeline.set_ylabel("Cumulative MU",fontsize=9);timeline.set_xlabel("Nominal delivery time (s)",fontsize=9)
    marker=timeline.axvline(start,color=jaw,linewidth=1.5)
    dot0,=timeline.plot([],[],"o",color=expected,markersize=5,zorder=5)
    dot1,=timeline.plot([],[],"o",color=actual,markersize=4,zorder=5)
    legend=timeline.legend(loc="upper left",fontsize=8,frameon=False,labelcolor=muted,ncol=2)
    fig.text(.965,.031,"Green/blue: open projected aperture    ·    dashed amber: jaws    ·    grey: MLC banks",
             color=muted,fontsize=8,ha="right")

    def update(frame):
        for kind in states:
            q=states[kind];l,r,op,shade,outline,info=art[kind]
            le=np.clip(q["left"][frame],x0,x1);re=np.clip(q["right"][frame],x0,x1)
            l.set_verts(rect_vertices(x0,le,pe[:-1],pe[1:]))
            r.set_verts(rect_vertices(re,x1,pe[:-1],pe[1:]))
            ox0=np.clip(q["aperture_left_mm"][frame],x0,x1);ox1=np.clip(q["aperture_right_mm"][frame],x0,x1)
            oy0=np.clip(q["aperture_y_lower_mm"][frame],y0,y1);oy1=np.clip(q["aperture_y_upper_mm"][frame],y0,y1)
            good=(ox1>ox0)&(oy1>oy0)
            op.set_verts(rect_vertices(ox0[good],ox1[good],oy0[good],oy1[good]))
            jl=float(-q["jaw_x1_mm"][frame]);jr=float(q["jaw_x2_mm"][frame])
            jb=float(-q["jaw_y1_mm"][frame]);jt=float(q["jaw_y2_mm"][frame])
            cx0,cx1=np.clip([jl,jr],x0,x1);cy0,cy1=np.clip([jb,jt],y0,y1)
            if cx1<=cx0 or cy1<=cy0:
                shade.set_verts(rect_vertices(np.array([x0]),np.array([x1]),np.array([y0]),np.array([y1])))
                outline.set_visible(False)
            else:
                shade.set_verts(rect_vertices([x0,cx1,cx0,cx0],[cx0,x1,cx1,cx1],
                                               [y0,y0,y0,cy1],[y1,y1,cy0,y1]))
                outline.set_bounds(jl,jb,jr-jl,jt-jb);outline.set_visible(True)
            info.set_text(f"Open area {q['aperture_open_area_mm2'][frame]:.1f} mm²\n"
                          f"Collimator {q['collimator_deg'][frame]:.2f}°")
        qe,qa=states["expected"],states["actual"]
        for line,q in ((dl0,qe),(dl1,qa)):
            r=math.radians(q["gantry_deg"][frame]);line.set_data([0,.91*math.sin(r)],[0,.91*math.cos(r)])
        gexp.set_text(f"Expected {qe['gantry_deg'][frame]:.2f}°")
        gact.set_text(f"Recorded {qa['gantry_deg'][frame]:.2f}°")
        marker.set_xdata([t[frame],t[frame]])
        dot0.set_data([t[frame]],[qe["mu"][frame]])
        dot1.set_data([t[frame]],[qa["mu"][frame]])
        frame_info.set_text(f"{t[frame]:.2f} / {end:.2f} s  ·  {speed:g}× playback")
        if mapped:
            frame_detail.set_text(f"HD120   ·   {qa['mu'][frame]:.2f} MU")
        else:
            frame_detail.set_text(f"Segment {qa['segment_id'][frame]}  ·  ref CP bin {qa['reference_cp_bin'][frame]:g}  ·  {qa['mu'][frame]:.2f} MU")

    writer=FFMpegWriter(fps=fps,codec="libx264",bitrate=-1,
        metadata={"title":"Mapped aperture playback" if mapped else "Native log aperture playback","comment":"Research visualization, not patient-coordinate geometry or dose"},
        extra_args=["-pix_fmt","yuv420p","-crf",str(crf),"-preset","fast","-movflags","+faststart"])
    # Render into a private same-filesystem staging directory; never leave incomplete output.
    out=Path(out).expanduser().absolute()
    if out.exists(): raise FileExistsError(out)
    out.parent.mkdir(parents=True,exist_ok=True)
    stage=Path(tempfile.mkdtemp(prefix=".movie-",dir=out.parent))
    tmp=stage/"delivery.mp4"
    try:
        print(f"Rendering {len(t):,} frames at {fps} fps ({len(t)/fps:.2f} s video), {width}×{height}",flush=True)
        with writer.saving(fig,str(tmp),100):
            for i in range(len(t)):
                update(i);writer.grab_frame(facecolor=bg)
                if (i+1)%max(1,len(t)//10)==0 or i==len(t)-1:
                    print(f"Frames: {i+1:,}/{len(t):,}",flush=True)
        if out.exists(): raise FileExistsError(out)
        tmp.rename(out)
    finally:
        plt.close(fig)
        shutil.rmtree(stage,ignore_errors=True)
    print("Exported:",out)
    return len(t)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--delivery",type=Path,help="Existing dynamic delivery.npz")
    g.add_argument("--session",type=Path,help="Mapped viewer session.json")
    p.add_argument("--beam-number",type=int,help="Beam number in a mapped session")
    p.add_argument("--rp-angles",action="store_true",help="Show static RP collimator for mapped input")
    g.add_argument("--demo",action="store_true",help="Synthetic moving aperture and arc")
    p.add_argument("--out",type=Path,required=True,help="New .mp4 output path")
    p.add_argument("--fps",type=int,default=30)
    p.add_argument("--speed",type=float,default=4.,help="Nominal seconds per video second")
    p.add_argument("--start-s",type=float);p.add_argument("--end-s",type=float)
    p.add_argument("--width",type=int,default=1280);p.add_argument("--height",type=int,default=720)
    p.add_argument("--full-field",action="store_true",help="Show full nominal 400 mm x MLC height")
    p.add_argument("--crf",type=int,default=20,help="H.264 quality, lower is higher quality")
    args=p.parse_args(argv)
    if args.out.suffix.lower()!=".mp4":p.error("--out must end in .mp4")
    if args.out.expanduser().exists():p.error("Output exists, choose a new filename")
    try:
        if args.session:
            if not args.beam_number: p.error("--session requires --beam-number")
            a=load_session(args.session.expanduser(), args.beam_number, args.rp_angles)
        else:
            if args.beam_number is not None or args.rp_angles: p.error("Beam and angle options require --session")
            a=demo_delivery() if args.demo else load_delivery(args.delivery.expanduser())
        times=a["time_s"]
        start=float(times[0]) if args.start_s is None else args.start_s
        end=float(times[-1]) if args.end_s is None else args.end_s
        render(a,args.out,start,end,args.speed,args.fps,args.width,args.height,args.full_field,args.demo,args.crf)
    except (OSError,ValueError,RuntimeError,KeyError,TypeError,subprocess.CalledProcessError) as exc:
        p.exit(1,f"MP4 export failed: {exc}\n")
    return 0

if __name__=="__main__":
    raise SystemExit(main())
