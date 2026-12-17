#!/usr/bin/env python3
"""Fractional-pixel, MU-weighted geometric aperture reconstruction (research only)."""
from __future__ import annotations

import argparse
import json
import math
import shutil
import tempfile
from pathlib import Path
import numpy as np

SCHEMA = "dosimetry.fractional_fluence.v1"


def leaf_edges(model):
    """Centered nominal isocentric pair widths, ascending pylinac pair IDs."""
    if model == 2:
        widths = [10.] * 10 + [5.] * 40 + [10.] * 10
    elif model == 3:
        widths = [5.] * 14 + [2.5] * 32 + [5.] * 14
    else:
        raise ValueError("Only model 2 (Millennium 120) and 3 (HD120) supported")
    return np.r_[0., np.cumsum(widths)] - sum(widths) / 2


def grid_edges(lo, hi, spacing):
    n = math.ceil((hi - lo) / spacing - 1e-10)
    return np.linspace(lo, hi, n+1, dtype=np.float64)


def overlap(lo, hi, edges):
    """Fraction of every grid cell covered by each interval [lo, hi]."""
    return np.clip(np.minimum(hi[:, None], edges[None, 1:]) -
                   np.maximum(lo[:, None], edges[None, :-1]), 0., None) / np.diff(edges)


def finite_array(data, key, shape):
    a = np.asarray(data[key], dtype=np.float64)
    if a.shape != shape or not np.isfinite(a).all():
        raise ValueError(f"Invalid shape or nonfinite data for {key}: expected {shape}")
    return a


def prepare(data, meta, kind, allow_unverified_scale3=False):
    if meta.get("schema") != "dosimetry.trajectory.v1":
        raise ValueError("Expected trajectory parser v0.1 schema")
    if meta.get("truncated") is not False:
        raise ValueError("Truncated or unknown completeness: refusing reconstruction")
    if meta.get("axis_scale_code") not in (1, 2):
        if not (allow_unverified_scale3 and meta.get("axis_scale_code") == 3
                and meta.get("log_version") == 5.0):
            raise ValueError(f"Unknown source axis scale {meta.get('axis_scale_code')!r} "
                             f"for log version {meta.get('log_version')!r}. "
                             "For research-only v5.0/code 3, use --allow-unverified-scale3.")
    n = int(meta["snapshot_count"])
    if n < 2 or meta.get("mlc_leaf_count") != 120:
        raise ValueError("Need >=2 snapshots and exactly 120 leaves")
    if not np.array_equal(data["leaf_ids"], np.arange(1, 121)):
        raise ValueError("Unexpected leaf ID order")
    if not np.array_equal(data["snapshot"], np.arange(n)):
        raise ValueError("Unexpected snapshot indices")
    t = finite_array(data, "time_s", (n,))
    if np.any(np.diff(t) <= 0):
        raise ValueError("Sample times must strictly increase")
    mlc = finite_array(data, f"mlc_{kind}_mm", (n, 120))
    jaws = np.column_stack([finite_array(data, f"jaw_{axis}_mm_{kind}", (n,))
                            for axis in ("x1", "x2", "y1", "y2")])
    mu = finite_array(data, f"mu_{kind}", (n,))
    if abs(mu[0]) > 1e-6:
        raise ValueError(f"{kind}: nonzero initial cumulative MU; prior geometry unavailable")
    dmu = np.diff(mu)
    saved_delta = np.asarray(data[f"delta_mu_{kind}"], dtype=float)
    if saved_delta.shape != (n,) or not np.isnan(saved_delta[0]) or not np.allclose(saved_delta[1:], dmu, rtol=1e-9, atol=1e-10):
        raise ValueError(f"{kind}: inconsistent delta MU")
    if np.any(dmu < -1e-6):
        raise ValueError(f"{kind}: appreciable cumulative MU decrease; segment/reset interpretation required")
    # Explicit accounting of tolerably small negative readout increments.
    w = np.maximum(dmu, 0.)
    # Coordinate convention of pylinac aperture map, not patient IEC coordinates.
    # Pair p is [-position(p+60), +position(p)].
    # Jaws clip x=[-X1,+X2], y=[-Y1,+Y2].
    geom = np.column_stack((-mlc[:, 60:], mlc[:, :60],
                            -jaws[:, 0], jaws[:, 1], -jaws[:, 2], jaws[:, 3]))
    hold = finite_array(data, f"beam_hold_{kind}", (n,))
    hold_touch = (hold[:-1] != 0) | (hold[1:] != 0)
    info = dict(mu_initial=float(mu[0]), mu_final=float(mu[-1]),
                net_observed_mu=float(mu[-1]-mu[0]), integrated_positive_mu=float(w.sum()),
                tiny_negative_mu_removed=float(-np.minimum(dmu,0.).sum()),
                positive_intervals=int(np.count_nonzero(w)),
                positive_mu_touching_nonzero_hold=float(w[hold_touch].sum()))
    return geom, w, info


def sample_intervals(geom, weights, motion_step, max_substeps):
    """Midpoint composite quadrature in MU; no interpolation across MU resets."""
    active = np.flatnonzero(weights > 0)
    # Calculate subdivisions from all raw edge displacements, not only clipped edges.
    move = np.max(np.abs(geom[active+1] - geom[active]), axis=1)
    required = np.maximum(1, np.ceil(move / motion_step))
    if not np.isfinite(required).all() or np.any(required > max_substeps):
        raise ValueError("Interval subdivision limit exceeded; investigate motion jump or increase --max-substeps")
    return active, required.astype(np.int64)


def integrate(geom, weights, pair_edges, xedges, yedges, motion_step,
              max_substeps=256, batch=256):
    """Compute per-pixel MU-weighted exposed area fraction on a physical grid.

    Geometry is piecewise linear between log endpoints; MU distributed uniformly
    within each interval. Spatial rectangle overlap is exact at each quadrature
    point. No rounding, static-leaf shortcut, or beam-hold sample deletion.
    """
    active, nsub = sample_intervals(geom, weights, motion_step, max_substeps)
    nx, ny = len(xedges)-1, len(yedges)-1
    out = np.zeros((ny, nx), dtype=np.float64)
    total_area_mu = 0.
    total_area_in_grid_mu = 0.
    if not len(active):
        return out, dict(quadrature_samples=0, max_substeps_used=0, aperture_area_mu_mm2=0.,
                         grid_integral_mu_mm2=0., outside_grid_area_mu_mm2=0.,
                         spatial_conservation_error_mu_mm2=0.)
    # Per-pair y pixel range, accounting for partial rows at MLC boundaries.
    yranges = [(max(0, int(np.searchsorted(yedges, lo, side="right")-1)),
                min(ny, int(np.searchsorted(yedges, hi, side="left"))))
               for lo, hi in zip(pair_edges[:-1], pair_edges[1:])]
    # Batch expanded quadrature samples, with capped working memory.
    for start in range(0, len(active), batch):
        inds = active[start:start+batch]
        ns = nsub[start:start+batch]
        idx = np.repeat(inds, ns)
        offsets = np.arange(int(ns.sum())) - np.repeat(np.cumsum(ns)-ns, ns)
        f = (offsets+0.5) / np.repeat(ns, ns)
        ww = np.repeat(weights[inds] / ns, ns)
        # Limit each interpolation/overlap batch, including at fine resolution.
        for q in range(0, len(idx), batch):
            use = idx[q:q+batch]
            frac = f[q:q+batch, None]
            w = ww[q:q+batch]
            g = geom[use]*(1-frac) + geom[use+1]*frac
            for p, (ys, ye) in enumerate(yranges):
                xl = np.maximum(g[:,p], g[:,120])
                xr = np.minimum(g[:,p+60], g[:,121])
                yl = np.maximum(pair_edges[p], g[:,122])
                yr = np.minimum(pair_edges[p+1], g[:,123])
                area = np.maximum(xr-xl,0.) * np.maximum(yr-yl,0.)
                total_area_mu += float(w @ area)
                cx = np.maximum(np.minimum(xr,xedges[-1])-np.maximum(xl,xedges[0]),0.)
                cy = np.maximum(np.minimum(yr,yedges[-1])-np.maximum(yl,yedges[0]),0.)
                total_area_in_grid_mu += float(w @ (cx*cy))
                good = (xr>xl)&(yr>yl)&(cx>0)&(cy>0)
                if not np.any(good) or ye <= ys:
                    continue
                xl,xr,yl,yr,wg = xl[good],xr[good],yl[good],yr[good],w[good]
                xs=max(0,int(np.searchsorted(xedges,xl.min(),side="right")-1))
                xe=min(nx,int(np.searchsorted(xedges,xr.max(),side="left")))
                if xe <= xs:
                    continue
                fx = overlap(xl,xr,xedges[xs:xe+1])
                fy = overlap(yl,yr,yedges[ys:ye+1])
                out[ys:ye,xs:xe] += (fy*wg[:,None]).T @ fx
    integral = float(np.diff(yedges) @ out @ np.diff(xedges))
    return out, dict(quadrature_samples=int(nsub.sum()), max_substeps_used=int(nsub.max()),
                     aperture_area_mu_mm2=total_area_mu, grid_integral_mu_mm2=integral,
                     outside_grid_area_mu_mm2=max(0.,total_area_mu-total_area_in_grid_mu),
                     spatial_conservation_error_mu_mm2=integral-total_area_in_grid_mu)


def diagnostic_maps(data, meta, resolution=.5, motion_step=None, max_substeps=256, batch=256,
                    refine=False, allow_unverified_scale3=False):
    if not math.isfinite(resolution) or not .1 <= resolution <= 5:
        raise ValueError("resolution must be between 0.1 and 5 mm")
    if motion_step is None:
        motion_step = min(.25,resolution/2)
    if not math.isfinite(motion_step) or motion_step <= 0:
        raise ValueError("motion step must be positive and finite")
    if not 1 <= max_substeps <= 4096 or not 1 <= batch <= 4096:
        raise ValueError("invalid subdivision or batch limit")
    pe = leaf_edges(meta["mlc_model_code"])
    xe,ye = grid_edges(-200,200,resolution),grid_edges(pe[0],pe[-1],resolution)
    if (len(xe)-1)*(len(ye)-1)>16_000_000:
        raise ValueError("Grid too large")
    arrays = dict(x_edges_mm=xe,y_edges_mm=ye,leaf_pair_edges_mm=pe,
                  right_leaf_ids=np.arange(1,61),left_leaf_ids=np.arange(61,121))
    summary = dict(schema=SCHEMA, source_schema=meta["schema"],
                   mlc_model_code=meta["mlc_model_code"], axis_scale_code=meta["axis_scale_code"],
                   source_log_version=meta.get("log_version"),
                   axis_scale_verified=False,
                   grid_shape=[len(ye)-1,len(xe)-1], dx_mm=float(np.diff(xe)[0]),
                   dy_mm=float(np.diff(ye)[0]), motion_step_mm=motion_step,
                   units="MU-weighted projected geometric open-area fraction (MU), not particle fluence or dose",
                   coordinate_convention="x and y native aperture axes, nominal isocentric widths; y increases with original pair ID; not IEC patient coordinates",
                   interval_model="linear leaf and jaw positions; uniform MU per observed interval; midpoint quadrature",
                   hold_policy="retain all positive MU increments; flag those touching nonzero hold code",
                   warnings=[])
    experimental = (meta.get("axis_scale_code") == 3 and meta.get("log_version") == 5.0
                    and allow_unverified_scale3)
    summary["experimental_scale3_override"] = experimental
    if experimental:
        summary["warnings"].append(
            "EXPERIMENTAL: original v5.0 axis scale code 3 is not defined in the available "
            "pylinac documentation. Applying the same native aperture-coordinate assumptions "
            "as pylinac; no verified coordinate conversion. Not for clinical use.")
    summary["axis_scale_documented"] = meta.get("axis_scale_code") in (1, 2)
    for kind in ("actual","expected"):
        g,w,info=prepare(data,meta,kind,allow_unverified_scale3=allow_unverified_scale3)
        active = np.flatnonzero(w > 0)
        if active.size:
            ids = np.unique(np.r_[active,active+1])
            gg = g[ids]
            info["active_endpoint_jaw_bounds_mm"] = {
                k: [float(gg[:, i].min()), float(gg[:, i].max())]
                for k,i in (("x_left",120),("x_right",121),("y_lower",122),("y_upper",123))}
            info["active_endpoint_leaf_edges_range_mm"] = [float(gg[:,:120].min()),float(gg[:,:120].max())]
            info["active_endpoint_crossed_x_jaw_samples"] = int(np.sum(gg[:,121]<gg[:,120]))
            info["active_endpoint_crossed_y_jaw_samples"] = int(np.sum(gg[:,123]<gg[:,122]))
            if info["active_endpoint_crossed_x_jaw_samples"] or info["active_endpoint_crossed_y_jaw_samples"]:
                summary["warnings"].append(f"{kind}: crossed jaw bounds at positive-MU interval endpoint(s); inspect coordinate assumptions.")
        arr,stats=integrate(g,w,pe,xe,ye,motion_step,max_substeps,batch)
        if abs(stats["spatial_conservation_error_mu_mm2"]) > max(1e-7,stats["aperture_area_mu_mm2"]*1e-9):
            raise RuntimeError("Spatial area conservation check failed")
        if stats["outside_grid_area_mu_mm2"] > max(1e-7,stats["aperture_area_mu_mm2"]*1e-9):
            summary["warnings"].append(f"{kind}: nonzero geometric exposure outside output grid")
        if np.max(arr) > w.sum()+max(1e-8,w.sum()*1e-9) or np.min(arr)<-1e-9:
            raise RuntimeError("Map violates geometric MU bounds")
        if refine:
            fine, fine_stats=integrate(g,w,pe,xe,ye,motion_step/2,max_substeps,batch)
            diff=fine-arr
            stats["temporal_refinement"] = dict(half_step_mm=motion_step/2,
                max_abs_pixel_change_mu=float(np.max(np.abs(diff))),
                rms_pixel_change_mu=float(np.sqrt(np.mean(diff**2))),
                area_integral_change_mu_mm2=float(fine_stats["grid_integral_mu_mm2"]-stats["grid_integral_mu_mm2"]),
                refined_quadrature_samples=fine_stats["quadrature_samples"])
            del fine,diff
        arrays[kind]=arr
        summary[kind]={**info,**stats, "max_pixel_mu":float(arr.max())}
    arrays["difference"]=arrays["actual"]-arrays["expected"]
    d=arrays["difference"]
    summary["difference"]={"max_abs_pixel_mu":float(np.max(np.abs(d))),
                           "rms_pixel_mu":float(np.sqrt(np.mean(d*d))),
                           "signed_area_integral_mu_mm2":float(np.diff(ye) @ d @ np.diff(xe))}
    return arrays,summary


def synthetic_demo():
    """Reproduce closed leaf rounding sensitivity in a controlled phantom-free case."""
    n=3
    d={"snapshot":np.arange(n),"time_s":np.arange(n,dtype=float)*.02,"leaf_ids":np.arange(1,121)}
    for kind in ("actual","expected"):
        mlc=np.zeros((n,120))
        # Broad central field plus a nominally closed stationary outer pair at x=7.49.
        mlc[:,20:40]=25.
        mlc[:,80:100]=25.
        p=55
        mlc[:,p]=7.53 if kind=="actual" else 7.49
        mlc[:,p+60]=-7.49
        d[f"mlc_{kind}_mm"]=mlc
        for ax in ("x1","x2","y1","y2"):
            d[f"jaw_{ax}_mm_{kind}"]=np.full(n,100. if ax.startswith("y") else 50.)
        d[f"mu_{kind}"]=np.array([0.,50.,100.])
        d[f"delta_mu_{kind}"]=np.array([np.nan,50.,50.])
        d[f"beam_hold_{kind}"]=np.zeros(n)
    return d,dict(schema="dosimetry.trajectory.v1",truncated=False,axis_scale_code=1,
                  mlc_model_code=3,snapshot_count=n,mlc_leaf_count=120)


def plot_map(out, arrays, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ex=[arrays["x_edges_mm"][0],arrays["x_edges_mm"][-1],
        arrays["y_edges_mm"][0],arrays["y_edges_mm"][-1]]
    actual,expected,d=(arrays[k] for k in ("actual","expected","difference"))
    vmax=max(float(actual.max()),float(expected.max()),1e-9)
    dmax=max(float(np.abs(d).max()),1e-9)
    fig,axs=plt.subplots(1,3,figsize=(15,5.8),layout="constrained")
    for ax,a,title in zip(axs,(expected,actual,d),("Log-expected","Log-recorded","Recorded − expected")):
        delta=title.startswith("Recorded −")
        im=ax.imshow(a,extent=ex,origin="lower",aspect="equal",interpolation="nearest",
                     cmap="coolwarm" if delta else "viridis",
                     vmin=-dmax if delta else 0,vmax=dmax if delta else vmax)
        ax.set(title=title,xlabel="Native aperture x (mm)",ylabel="Native pair-axis y (mm)")
        fig.colorbar(im,ax=ax,shrink=.7,label="MU-weighted exposure (MU)")
    title = "Fractional geometric aperture reconstruction — not dose"
    if summary.get("experimental_scale3_override"):
        title += "\nEXPERIMENTAL v5.0 axis scale 3 — coordinate convention unverified"
    fig.suptitle(title)
    fig.savefig(out/"fluence_fractional.png",dpi=160)
    plt.close(fig)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    group=p.add_mutually_exclusive_group(required=True)
    group.add_argument("--trajectory",type=Path,help="Path to trajectory.npz from parser")
    group.add_argument("--demo",action="store_true",help="Synthetic closed-leaf example")
    p.add_argument("--metadata",type=Path,help="Parser summary.json; defaults to NPZ sibling")
    p.add_argument("--out",type=Path,required=True,help="New output directory")
    p.add_argument("--resolution-mm",type=float,default=.5)
    p.add_argument("--motion-step-mm",type=float,help="Maximum un-clipped edge motion per substep (default min(0.25, resolution/2))")
    p.add_argument("--max-substeps",type=int,default=256)
    p.add_argument("--refine",action="store_true",help="Also compare reconstruction with half motion step")
    p.add_argument("--no-plots",action="store_true")
    p.add_argument("--allow-unverified-scale3",action="store_true",help="Research-only v5.0/code 3 override; native mapping assumption NOT validated")
    args=p.parse_args(argv)
    out=args.out.expanduser().absolute()
    if out.exists(): p.error("Output directory already exists; choose a new --out")
    if args.demo and args.metadata: p.error("--metadata is not used with --demo")
    try:
        if args.demo:
            data,meta=synthetic_demo()
        else:
            path=args.trajectory.expanduser()
            meta=json.loads((args.metadata or path.with_name("summary.json")).expanduser().read_text())
            with np.load(path,allow_pickle=False) as source:
                data={key:source[key] for key in source.files}
        arr,s=diagnostic_maps(data,meta,args.resolution_mm,args.motion_step_mm,
                              args.max_substeps,refine=args.refine,allow_unverified_scale3=args.allow_unverified_scale3)
        s["source_kind"]="synthetic_demo" if args.demo else "parser_export"
        out.parent.mkdir(parents=True,exist_ok=True)
        stage=Path(tempfile.mkdtemp(prefix=".fluence-",dir=out.parent))
        try:
            np.savez_compressed(stage/"fluence_fractional.npz",**arr)
            (stage/"fluence_summary.json").write_text(json.dumps(s,indent=2,allow_nan=False)+"\n")
            if not args.no_plots: plot_map(stage,arr,s)
            if out.exists(): raise FileExistsError(out)
            stage.rename(out)
        except BaseException:
            shutil.rmtree(stage,ignore_errors=True)
            raise
    except (ValueError,KeyError,OSError,RuntimeError) as exc:
        p.exit(1,f"Reconstruction failed: {exc}\n")
    print(f"Grid: {s['grid_shape']} (y,x); spacing {s['dx_mm']:g} x {s['dy_mm']:g} mm")
    for kind in ("actual","expected"):
        print(f"{kind}: {s[kind]['integrated_positive_mu']:.6f} MU; "
              f"{s[kind]['quadrature_samples']:,} quadrature points")
    print(f"Maximum absolute map difference: {s['difference']['max_abs_pixel_mu']:.6g} MU")
    for warning in s["warnings"]: print("WARNING:",warning)
    print("Exported:",out)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
