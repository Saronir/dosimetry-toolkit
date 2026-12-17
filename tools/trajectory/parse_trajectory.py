#!/usr/bin/env python3
"""Trajectory log export for research; not clinical QA or delivered dose."""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import sys
import tempfile
from importlib.metadata import version, PackageNotFoundError
from pathlib import Path

import numpy as np

SCHEMA = "dosimetry.trajectory.v1"
MU_EPS = 1e-6

# Convert documented pylinac centimetres to millimetres. Do not reinterpret signs,
# bank numbering, reference planes, or machine/modified-IEC coordinate scales.
REQUIRED = (
    ("gantry_deg", "gantry", 1),
    ("collimator_deg", "collimator", 1),
    ("jaw_x1_mm", "jaws.x1", 10),
    ("jaw_x2_mm", "jaws.x2", 10),
    ("jaw_y1_mm", "jaws.y1", 10),
    ("jaw_y2_mm", "jaws.y2", 10),
    ("mu", "mu", 1),
    ("beam_hold", "beam_hold", 1),
    ("control_point", "control_point", 1),
    ("carriage_a_mm", "carriage_A", 10),
    ("carriage_b_mm", "carriage_B", 10),
    ("couch_vertical_mm", "couch.vert", 10),
    ("couch_longitudinal_mm", "couch.long", 10),
    ("couch_lateral_mm", "couch.latl", 10),
    ("couch_rotation_deg", "couch.rotn", 1),
)
OPTIONAL = (
    ("couch_pitch_deg", "couch.pitch", 1),
    ("couch_roll_deg", "couch.roll", 1),
)
CIRCULAR = {"gantry_deg", "collimator_deg", "couch_rotation_deg"}


def dotted(obj, name):
    for part in name.split("."):
        obj = getattr(obj, part, None)
        if obj is None:
            return None
    return obj


def checked_vector(value, n, name):
    a = np.asarray(value, dtype=np.float64)
    if a.shape != (n,):
        raise ValueError(f"{name}: expected {n} snapshots, got {a.shape}")
    if not np.isfinite(a).all():
        raise ValueError(f"{name}: nonfinite sample")
    return a


def sample_axis(obj, n, name, multiplier):
    return tuple(
        checked_vector(getattr(obj, kind), n, f"{name}.{kind}") * multiplier
        for kind in ("actual", "expected")
    )


def angular_error(actual, expected):
    return (actual - expected + 180.0) % 360.0 - 180.0


def delta_mu(mu):
    """Signed difference from preceding sample; first interval is unobserved."""
    return np.r_[np.nan, np.diff(mu)]


def extract(log):
    """Convert a pylinac TrajectoryLog to numeric arrays and a metadata dict."""
    h = log.header
    ad = log.axis_data
    n = int(h.num_snapshots)
    dt_ms = int(h.sampling_interval)
    if str(h.header).strip("\x00 ") != "VOSTL":
        raise ValueError("Not a Varian trajectory log")
    if n < 1 or dt_ms <= 0:
        raise ValueError("Invalid snapshot count or sampling interval")

    arrays = {
        "snapshot": np.arange(n, dtype=np.int64),
        "time_s": np.arange(n, dtype=np.float64) * dt_ms / 1000.0,
    }
    scalar_names = []
    for name, attr, factor in REQUIRED + OPTIONAL:
        axis = dotted(ad, attr)
        if axis is None:
            if (name, attr, factor) in OPTIONAL:
                continue
            raise ValueError(f"Required pylinac axis missing: {attr}")
        actual, expected = sample_axis(axis, n, name, factor)
        arrays[name+"_actual"] = actual
        arrays[name+"_expected"] = expected
        arrays[name+"_error"] = (angular_error(actual, expected)
                                    if name in CIRCULAR else actual - expected)
        scalar_names.append(name)

    leaves = ad.mlc.leaf_axes
    ids = sorted(leaves)
    if ids != list(range(1, int(h.num_mlc_leaves)+1)) or not ids:
        raise ValueError("Leaf axes inconsistent with header leaf count")
    if len(ids) % 2:
        raise ValueError("Odd number of MLC leaves")
    actual, expected = zip(*(sample_axis(leaves[i], n, f"leaf {i}", 10) for i in ids))
    arrays["leaf_ids"] = np.asarray(ids, dtype=np.int32)
    arrays["mlc_actual_mm"] = np.stack(actual, axis=1)
    arrays["mlc_expected_mm"] = np.stack(expected, axis=1)
    arrays["mlc_error_mm"] = arrays["mlc_actual_mm"] - arrays["mlc_expected_mm"]

    actual_mu = arrays["mu_actual"]
    expected_mu = arrays["mu_expected"]
    arrays["delta_mu_actual"] = da = delta_mu(actual_mu)
    arrays["delta_mu_expected"] = de = delta_mu(expected_mu)
    arrays["positive_mu_interval"] = da > MU_EPS
    arrays["mu_decrease_interval"] = da < -MU_EPS
    hold = arrays["beam_hold_actual"]
    # This is the documented automatic hold state, not a beam-current detector.
    arrays["hold_state_normal"] = hold == 0
    arrays["hold_state_at_interval_either_end"] = np.r_[False, (hold[:-1] != 0) | (hold[1:] != 0)]
    arrays["positive_mu_with_nonzero_hold_endpoint"] = (
        arrays["positive_mu_interval"] & arrays["hold_state_at_interval_either_end"]
    )

    # Explicit allow-list: no patient/plan/beam names, UIDs or original paths.
    scale = int(h.axis_scale)
    mlc_model = int(h.mlc_model)
    truncated = bool(h.is_truncated)
    counts = {str(float(k)): int(v) for k, v in zip(*np.unique(hold, return_counts=True))}
    warnings = []
    if truncated:
        warnings.append("Header indicates truncation; data represent a partial log.")
    if scale not in (1, 2):
        warnings.append("Unknown axis scale; no coordinate transformation attempted.")
    if not np.isin(hold, [0, 1, 2, 3]).all():
        warnings.append("Unknown actual beam-hold code(s).")
    if np.any(da < -MU_EPS) or np.any(de < -MU_EPS):
        warnings.append("Cumulative MU decreases; signed intervals retained; weighted diagnostics may be unavailable.")
    if abs(actual_mu[0]) > MU_EPS or abs(expected_mu[0]) > MU_EPS:
        warnings.append("First MU sample is nonzero; pre-first-sample delivery is not reconstructed.")

    subbeams = []
    for sb in getattr(getattr(log, "subbeams", None), "subbeams", []):
        item = {}
        for name in ("control_point", "sequence_num", "mu_delivered", "rad_time"):
            v = getattr(sb, name, None)
            if isinstance(v, (int, float, np.integer, np.floating)) and math.isfinite(float(v)):
                item[name] = float(v)
        subbeams.append(item)

    meta = {
        "schema": SCHEMA,
        "log_version": float(h.version),
        "snapshot_count": n,
        "sampling_interval_ms": dt_ms,
        "recorded_sample_span_s": float(arrays["time_s"][-1]),
        "axis_scale_code": scale,
        "axis_scale_description": {1: "machine scale", 2: "modified IEC 61217"}.get(scale, "unknown"),
        "mlc_model_code": mlc_model,
        "mlc_model_description": {2: "NDS 120 (e.g. Millennium)", 3: "NDS 120 HD"}.get(mlc_model, "unknown"),
        "mlc_leaf_count": len(ids),
        "mlc_array_order": "snapshot, ascending original 1-based pylinac leaf ID",
        "subbeam_count": int(h.num_subbeams),
        "subbeams": subbeams,
        "truncated": truncated,
        "axis_enum": np.asarray(h.axis_enum).astype(int).tolist(),
        "samples_per_axis": np.asarray(h.samples_per_axis).astype(int).tolist(),
        "scalar_axes": scalar_names,
        "actual_mu_start": float(actual_mu[0]),
        "actual_mu_end": float(actual_mu[-1]),
        "expected_mu_start": float(expected_mu[0]),
        "expected_mu_end": float(expected_mu[-1]),
        "observed_actual_mu_change": float(actual_mu[-1]-actual_mu[0]),
        "observed_expected_mu_change": float(expected_mu[-1]-expected_mu[0]),
        "sum_positive_actual_mu_intervals": float(np.nansum(da[da > MU_EPS])),
        "negative_actual_mu_intervals": int(np.sum(da < -MU_EPS)),
        "negative_expected_mu_intervals": int(np.sum(de < -MU_EPS)),
        "positive_actual_mu_intervals": int(np.sum(da > MU_EPS)),
        "positive_mu_with_nonzero_hold_endpoint": int(np.sum(arrays["positive_mu_with_nonzero_hold_endpoint"])),
        "sum_positive_mu_with_nonzero_hold_endpoint": float(np.sum(da[arrays["positive_mu_with_nonzero_hold_endpoint"]])),
        "sum_positive_mu_at_nonzero_hold_current_sample": float(np.sum(da[(da > MU_EPS) & (hold != 0)])),
        "actual_hold_code_counts": counts,
        "warnings": warnings,
        "notes": [
            "Actual means log-recorded, expected means log-expected, not independently measured or RTPLAN-verified.",
            "All recorded snapshots preserved. Nominal sample time is not complete wall-clock treatment time; manual pauses may be absent.",
            "Length axes converted from cm to mm; angular axes in degrees; original machine sign and axis-scale conventions retained.",
            "delta_mu is signed snapshot-to-snapshot change; first row is NaN (no preceding sample). No hold filtering or reset repair.",
            "Small positive MU changes with nonzero hold codes may reflect readout increments or state-transition sampling. They are flagged but not presumed to be radiation delivered during a hold.",
            "Hold and control-point codes are categorical/index-like; numerical differences are not physical position errors.",
            "No patient or plan identifiers intentionally exported. Review outputs and inputs under institutional data governance.",
            "Research only. No clinical dose, delivery certification, or pass/fail threshold."
        ]
    }
    return arrays, meta


def leaf_metrics(arrays):
    err = arrays["mlc_error_mm"]
    actual = arrays["mlc_actual_mm"]
    n = err.shape[0]
    w = arrays["delta_mu_actual"]
    active = w > MU_EPS
    weighted_ok = bool(active.any() and not (w < -MU_EPS).any())
    for i, leaf_id in enumerate(arrays["leaf_ids"]):
        e = err[:, i]
        yield {
            "leaf_id": int(leaf_id),
            "samples_all": n,
            "positive_mu_interval_samples": int(active.sum()),
            "mean_error_mm": float(np.mean(e)),
            "rms_error_mm": float(np.sqrt(np.mean(e**2))),
            "p95_abs_error_mm": float(np.percentile(np.abs(e), 95)),
            "max_abs_error_mm": float(np.max(np.abs(e))),
            "recorded_range_mm": float(np.ptp(actual[:, i])),
            "endpoint_mu_weighted_rms_mm": (
                float(np.sqrt(np.average(e[active]**2, weights=w[active])))
                if weighted_ok else None
            ),
        }


def compute_fluence(log, arrays, meta, resolution_mm):
    """Optional built-in pylinac diagnostic, not an independent dose/fluence engine."""
    if meta["truncated"] or meta["negative_actual_mu_intervals"] or meta["negative_expected_mu_intervals"]:
        raise ValueError("Truncation or nonmonotonic MU: fluence diagnostic skipped")
    if abs(meta["actual_mu_start"]) > MU_EPS or abs(meta["expected_mu_start"]) > MU_EPS:
        raise ValueError("Nonzero initial MU: fluence diagnostic skipped")
    if meta["mlc_model_code"] not in (2, 3) or meta["mlc_leaf_count"] != 120:
        raise ValueError("MLC model not verified for built-in fluence diagnostic")
    if not hasattr(log, "fluence"):
        raise ValueError("No pylinac fluence object (e.g. imaging-only log)")
    result = {}
    for kind in ("actual", "expected"):
        values = np.asarray(getattr(log.fluence, kind).calc_map(resolution=resolution_mm), dtype=float).copy()
        if values.ndim != 2 or values.shape[0] != len(arrays["leaf_ids"])//2:
            raise ValueError(f"Unexpected pylinac fluence shape: {values.shape}")
        if not np.isfinite(values).all() or (values < -MU_EPS).any():
            raise ValueError("Invalid pylinac fluence values")
        result[kind] = values
    if result["actual"].shape != result["expected"].shape:
        raise ValueError("Mismatched fluence grid shapes")
    result["difference"] = result["actual"] - result["expected"]
    info = {
        "status": "computed",
        "method": "pylinac built-in MLC fluence (exclude_beam_off=True)",
        "x_resolution_mm": resolution_mm,
        "shape": list(result["actual"].shape),
        "row_description": "pylinac leaf-pair row index; not a uniform physical y grid",
        "units": "pylinac native MU-weighted aperture-map values, not absolute particle fluence or dose",
        "max_abs_difference_native": float(np.max(np.abs(result["difference"]))),
        "sum_positive_actual_mu_at_nonzero_hold_current_sample": meta["sum_positive_mu_at_nonzero_hold_current_sample"],
        "warning": "Geometric diagnostic only. Both maps can depend on recorded jaw data and pylinac's static-leaf/hold assumptions; not independently reconstructed RTPLAN fluence. No leaf transmission, scatter, gantry projection or clinical gamma."
    }
    return result, info


def write_csv(path, columns, arrays):
    n = arrays[columns[0]].shape[0]
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(columns)
        for row in range(n):
            writer.writerow("" if isinstance(v, (float, np.floating)) and not math.isfinite(v) else v
                            for v in (arrays[k][row] for k in columns))


def write_leaf_csv(path, arrays):
    ids = arrays["leaf_ids"]
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["snapshot", "time_s"] +
                   [f"leaf_{k:03d}_{kind}_mm" for kind in ("actual", "expected") for k in ids])
        for i in range(len(arrays["snapshot"])):
            w.writerow([i, arrays["time_s"][i], *arrays["mlc_actual_mm"][i], *arrays["mlc_expected_mm"][i]])


def plots(folder, a, metrics, fluence, meta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t = a["time_s"]
    fig, ax = plt.subplots(4, 1, figsize=(11, 9), sharex=True, layout="constrained")
    for kind, style in (("expected", "--"), ("actual", "-")):
        ax[0].plot(t, a["mu_"+kind], style, label=kind)
        ax[1].plot(t, a["gantry_deg_"+kind], style, label=kind)
        ax[2].plot(t, a["collimator_deg_"+kind], style, label=kind)
    ax[3].step(t, a["beam_hold_actual"], where="post", color="tab:red")
    for x, ylabel in zip(ax, ("Cumulative MU", "Gantry (deg)", "Collimator (deg)", "Hold state code")):
        x.set_ylabel(ylabel)
        x.grid(alpha=.25)
    ax[0].legend()
    for x, name in ((ax[1], "gantry_deg"), (ax[2], "collimator_deg")):
        angles=np.r_[a[name+"_actual"],a[name+"_expected"]]
        if np.ptp(angles) < 1:
            center=float((angles.max()+angles.min())/2)
            x.set_ylim(center-.5,center+.5)
    ax[3].set_yticks([0,1,2,3])
    ax[-1].set_xlabel("Nominal sample time (s)")
    fig.suptitle("Trajectory snapshots — research diagnostic")
    fig.savefig(folder/"delivery.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(2,2, figsize=(11,6), sharex=True, layout="constrained")
    for x, name in zip(ax.ravel(), ("jaw_x1_mm", "jaw_x2_mm", "jaw_y1_mm", "jaw_y2_mm")):
        x.plot(t,a[name+"_expected"],"--",label="expected")
        x.plot(t,a[name+"_actual"],"-",label="recorded")
        x.set(title=name, xlabel="Nominal sample time (s)", ylabel="Log position (mm)")
        x.grid(alpha=.25)
        positions=np.r_[a[name+"_actual"],a[name+"_expected"]]
        if np.ptp(positions) < 1:
            center=float((positions.max()+positions.min())/2)
            x.set_ylim(center-.5,center+.5)
    ax[0,0].legend()
    fig.savefig(folder/"jaws.png",dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(2, 1, figsize=(11, 8), layout="constrained")
    error = a["mlc_error_mm"]
    bound = max(float(np.abs(error).max()), 1e-9)
    # Heatmap columns are full, uniformly sampled snapshots, no interpolation.
    dt=meta["sampling_interval_ms"]/1000.0
    im=ax[0].imshow(error.T, origin="lower", aspect="auto", interpolation="nearest",
                    extent=[-dt/2, t[-1]+dt/2, .5, len(a["leaf_ids"])+.5],
                    cmap="coolwarm", vmin=-bound, vmax=bound)
    ax[0].set(xlabel="Nominal sample time (s)",ylabel="Original leaf ID",title="Recorded − expected MLC position")
    fig.colorbar(im,ax=ax[0],label="Error (mm)")
    ids=[r["leaf_id"] for r in metrics]
    ax[1].bar(ids,[r["rms_error_mm"] for r in metrics],label="All snapshots",color="tab:blue")
    weighted=[r["endpoint_mu_weighted_rms_mm"] for r in metrics]
    if all(v is not None for v in weighted):
        ax[1].plot(ids,weighted,label="MU-weighted interval endpoints",color="tab:orange")
    ax[1].set(xlabel="Original leaf ID",ylabel="RMS error (mm)", title="Per-leaf error")
    ax[1].legend()
    fig.savefig(folder/"mlc_errors.png",dpi=140)
    plt.close(fig)

    if fluence is not None:
        fig, ax = plt.subplots(1,3,figsize=(13,4.8),layout="constrained")
        hi=max(float(fluence["actual"].max()),float(fluence["expected"].max()),1e-9)
        diff=max(float(np.abs(fluence["difference"]).max()),1e-9)
        for x,key,title in zip(ax,("expected","actual","difference"),("Log-expected","Log-recorded","Recorded − expected")):
            color = dict(cmap="coolwarm",vmin=-diff,vmax=diff) if key=="difference" else dict(cmap="viridis",vmin=0,vmax=hi)
            dx=meta["fluence"]["x_resolution_mm"]
            left=-round(200/dx)*dx
            right=left+fluence[key].shape[1]*dx
            im=x.imshow(fluence[key],origin="lower",aspect="auto",interpolation="nearest",
                        extent=[left,right,.5,fluence[key].shape[0]+.5],**color)
            x.set(title=title,xlabel="Pylinac leaf-motion axis (mm)",ylabel="Leaf-pair row")
            fig.colorbar(im,ax=x,label="Native map units")
        fig.suptitle("Pylinac geometric fluence diagnostic — not dose")
        fig.savefig(folder/"fluence.png",dpi=140)
        plt.close(fig)


def export(log, out, *, fluence_requested=False, resolution_mm=1.0, wide_csv=False,
           make_plots=True, source_kind="local"):
    arrays, meta = extract(log)
    try:
        meta["pylinac_version"] = version("pylinac")
    except PackageNotFoundError:
        meta["pylinac_version"] = "not installed"
    meta["source_kind"] = source_kind
    meta["fluence"] = {"status": "not requested"}
    fluence = None
    if fluence_requested:
        try:
            fluence, meta["fluence"] = compute_fluence(log, arrays, meta, resolution_mm)
        except (ValueError, RuntimeError, IndexError, AttributeError, TypeError) as exc:
            # Numeric parsing is still useful even if the optional diagnostic fails.
            # Do not serialize arbitrary library exception text (may contain file data).
            meta["fluence"] = {"status": "skipped or failed", "exception_type": type(exc).__name__}
            meta["warnings"].append("Optional pylinac fluence diagnostic unavailable; inspect log/model and MU continuity.")
    metrics=list(leaf_metrics(arrays))
    meta["mlc_max_abs_error_mm_all_snapshots"] = float(np.abs(arrays["mlc_error_mm"]).max())
    meta["mlc_rms_error_mm_all_snapshots"] = float(np.sqrt(np.mean(arrays["mlc_error_mm"]**2)))
    out = Path(out).expanduser().absolute()
    if out.exists():
        raise FileExistsError(f"Output directory exists: {out}; choose a fresh --out")
    out.parent.mkdir(parents=True,exist_ok=True)
    stage = Path(tempfile.mkdtemp(prefix=".trajectory-", dir=out.parent))
    try:
        np.savez_compressed(stage/"trajectory.npz", **arrays)
        columns=["snapshot","time_s"]+[name+"_"+k for name in meta["scalar_axes"] for k in ("actual","expected","error")]
        columns += ["delta_mu_actual","delta_mu_expected","positive_mu_interval","mu_decrease_interval",
                    "hold_state_normal","hold_state_at_interval_either_end","positive_mu_with_nonzero_hold_endpoint"]
        write_csv(stage/"snapshots.csv",columns,arrays)
        with (stage/"mlc_metrics.csv").open("w",newline="",encoding="utf-8") as f:
            w=csv.DictWriter(f,fieldnames=list(metrics[0]))
            w.writeheader(); w.writerows(metrics)
        if wide_csv:
            write_leaf_csv(stage/"mlc_snapshots.csv",arrays)
        if fluence is not None:
            np.savez_compressed(stage/"fluence.npz",**fluence)
        if make_plots:
            plots(stage,arrays,metrics,fluence,meta)
        (stage/"summary.json").write_text(json.dumps(meta,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        if out.exists():
            raise FileExistsError(f"Output directory exists: {out}")
        stage.rename(out)
    except BaseException:
        shutil.rmtree(stage,ignore_errors=True)
        raise
    return meta


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--log", type=Path, help="Local Varian Trajectory .bin file")
    source.add_argument("--demo", action="store_true", help="Download/use pylinac public demo log")
    p.add_argument("--out", type=Path, required=True, help="New output directory (no overwrite)")
    p.add_argument("--fluence", action="store_true", help="Optional pylinac geometric fluence diagnostic")
    p.add_argument("--resolution-mm", type=float, default=1.0, help="Fluence x spacing in mm, default 1")
    p.add_argument("--leaf-csv", action="store_true", help="Also export wide leaf-position CSV")
    p.add_argument("--no-plots", action="store_true", help="Export numeric files only")
    args = p.parse_args(argv)
    if not math.isfinite(args.resolution_mm) or not .1 <= args.resolution_mm <= 10:
        p.error("--resolution-mm must be finite and between 0.1 and 10")
    if args.out.expanduser().exists():
        p.error("Output directory exists; choose a fresh --out")
    try:
        from pylinac import TrajectoryLog
        if args.demo:
            log=TrajectoryLog.from_demo(exclude_beam_off=True)
        else:
            path=args.log.expanduser()
            with path.open("rb") as f:
                if not f.read(16).startswith(b"VOSTL"):
                    raise ValueError("File does not have a VOSTL trajectory signature")
            log=TrajectoryLog(str(path),exclude_beam_off=True)
        meta=export(log,args.out,fluence_requested=args.fluence,resolution_mm=args.resolution_mm,
                    wide_csv=args.leaf_csv,make_plots=not args.no_plots,
                    source_kind="pylinac_demo" if args.demo else "local")
    except ImportError:
        p.exit(1,"Missing dependency: install pylinac, NumPy and Matplotlib in your environment.\n")
    except Exception as exc:
        p.exit(1,f"Trajectory export failed: {type(exc).__name__}: {exc}\n")
    print(f"Snapshots: {meta['snapshot_count']:,} | leaves: {meta['mlc_leaf_count']} | "
          f"interval: {meta['sampling_interval_ms']} ms")
    print(f"Actual MU: {meta['actual_mu_start']:.6f} -> {meta['actual_mu_end']:.6f} | "
          f"expected MU: {meta['expected_mu_start']:.6f} -> {meta['expected_mu_end']:.6f}")
    print(f"Axis scale: {meta['axis_scale_description']} | MLC model: {meta['mlc_model_description']}")
    print(f"Fluence diagnostic: {meta['fluence']['status']}")
    for warning in meta["warnings"]:
        print("WARNING:",warning,file=sys.stderr)
    print("Exported to",args.out)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
