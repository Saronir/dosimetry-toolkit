#!/usr/bin/env python3
"""Inspect a native log aperture at a chosen interval fraction or nominal time."""
import argparse
from pathlib import Path
import numpy as np
from reconstruct_delivery import interpolate_states


def locate_time(a,t):
    times=a["time_s"]
    if not np.isfinite(t) or t<times[0] or t>times[-1]:
        raise ValueError("Time is outside the nominal sampled span")
    i=min(int(np.searchsorted(times,t,side="right")-1),len(times)-2)
    return i,float((t-times[i])/(times[i+1]-times[i]))


def draw(path,a,i,f):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    fig,axs=plt.subplots(1,2,figsize=(11,5.8),layout="constrained",sharex=True,sharey=True)
    states={kind:interpolate_states(a,np.array([i]),np.array([f]),kind) for kind in ("expected","actual")}
    xmin=max(-200.,min(-q["jaw_x1_mm"][0] for q in states.values())-15)
    xmax=min(200.,max(q["jaw_x2_mm"][0] for q in states.values())+15)
    ymin=max(a["leaf_pair_edges_mm"][0],min(-q["jaw_y1_mm"][0] for q in states.values())-15)
    ymax=min(a["leaf_pair_edges_mm"][-1],max(q["jaw_y2_mm"][0] for q in states.values())+15)
    if xmax<=xmin or ymax<=ymin:
        xmin,xmax,ymin,ymax=-200.,200.,a["leaf_pair_edges_mm"][0],a["leaf_pair_edges_mm"][-1]
    for ax,(kind,q) in zip(axs,states.items()):
        for p,(lo,hi,b,t) in enumerate(zip(q["aperture_left_mm"][0],q["aperture_right_mm"][0],
                                      q["aperture_y_lower_mm"][0],q["aperture_y_upper_mm"][0])):
            if hi>lo and t>b: ax.add_patch(Rectangle((lo,b),hi-lo,t-b,facecolor="#139b87",edgecolor="#075e61",linewidth=.5))
        x1,x2,y1,y2=(-q["jaw_x1_mm"][0],q["jaw_x2_mm"][0],-q["jaw_y1_mm"][0],q["jaw_y2_mm"][0])
        if x2>x1 and y2>y1:
            ax.add_patch(Rectangle((x1,y1),x2-x1,y2-y1,fill=False,edgecolor="#db7727",linewidth=1.5,linestyle="--"))
        ax.set(xlim=(xmin,xmax),ylim=(ymin,ymax),xlabel="Native aperture x (mm)",ylabel="Native pair-axis y (mm)",
               title=f"Log-{kind}\nGantry {q['gantry_deg'][0]:.2f}° | collimator {q['collimator_deg'][0]:.2f}°\n"
                     f"Open area {q['aperture_open_area_mm2'][0]:.2f} mm²")
        ax.set_aspect("equal");ax.grid(alpha=.15)
    fig.suptitle(f"Native aperture, not dose | interval {i}, fraction {f:.3f}\n"
                 f"t = {states['actual']['t_s'][0]:.4f} s; segment {a['interval_segment_id'][i]} | coordinate mapping unverified")
    fig.savefig(path,dpi=160);plt.close(fig)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--delivery",type=Path,required=True)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument("--interval",type=int);g.add_argument("--time-s",type=float)
    p.add_argument("--fraction",type=float,default=.5)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    if args.out.exists(): p.error("Output already exists")
    try:
        with np.load(args.delivery,allow_pickle=False) as data:
            # Materialize once; prevents repeatedly decompressing large endpoint arrays.
            a={k:data[k] for k in data.files}
        i,f=locate_time(a,args.time_s) if args.time_s is not None else (args.interval,args.fraction)
        args.out.parent.mkdir(parents=True,exist_ok=True)
        draw(args.out,a,i,f)
    except (ValueError,IndexError,OSError,KeyError) as exc:
        p.exit(1,f"Aperture inspection failed: {exc}\n")
    print("Exported:",args.out)

if __name__=="__main__":
    main()
