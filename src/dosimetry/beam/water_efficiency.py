"""Compare the same phase-space intervals by paired whole-job estimates."""

import numpy as np

from ..head.transport import digest, write_json
from .matched_run import directory
from .reference import read_json
from .water_analysis import DEPTHS, table
from .water_benchmark import ARMS, check_suite
from .water_peak import estimate, resampling
from .water_run import check_job, native_stats
from .water_scores import Curve, centers, se, window

# Each row is a raw job score or a ratio of pooled scores. Keep the
# denominator explicitly so that both its uncertainty and pairing survive.
METRICS = {
    "CAX 15": ("d15", None),
    "CAX 100": ("d100", None),
    "CAX 250": ("d250", None),
    "X +30": ("x30", None),
    "Y +30": ("y30", None),
    "D100 / D15": ("d100", "d15"),
    "X +30 / CAX": ("x30", "d100"),
    "Y +30 / CAX": ("y30", "d100"),
}


def observe(w, dose):
    t, wt = window(w.xy, 0, 10)
    pdd = np.einsum("zyx,y,x->z", dose[:, t, t], wt, wt)
    raw = {}
    profiles = {}
    for depth in DEPTHS:
        z, wz = window(w.depth, depth, 8)
        cax = wz @ pdd[z]
        if depth in (15, 100, 250):
            raw[f"d{depth:g}"] = cax
        profiles[depth] = (
            np.einsum("zyx,z,y->x", dose[z, t, :], wz, wt),
            np.einsum("zyx,z,x->y", dose[z, :, t], wz, wt),
            cax,
        )
    side, weights = window(w.xy, 30, 6)
    raw["x30"], raw["y30"] = (curve[side] @ weights for curve in profiles[100][:2])
    return raw, pdd, profiles


def estimates(a, b):
    """Ratio of means and one influence value per record slice."""
    if np.count_nonzero(b) < 2 or b.mean() <= 0 or np.count_nonzero(a) < 2:
        return None, None
    q = a.mean() / b.mean()
    return q, (a - q * b) / b.mean()


def bootstrap_fom(a, b, weights, cpu):
    """Re-estimate the relative variance on each paired bootstrap draw."""
    a1, b1 = weights @ a, weights @ b
    with np.errstate(divide="ignore", invalid="ignore"):
        q = a1 / b1
        second = (
            weights @ (a * a)
            - 2 * q * (weights @ (a * b))
            + q * q * (weights @ (b * b))
        )
        rel2 = second / (len(a) - 1) / (a1 * a1)
        return np.where(
            (rel2 > 1e-18)
            & (weights @ (a > 0) >= 2 / len(a))
            & (weights @ (b > 0) >= 2 / len(a)),
            1 / (rel2 * cpu),
            np.nan,
        )


def metric_rows(raw, cpu, parts):
    n = len(raw["analogue"])
    weights = resampling(n, parts)
    rows = []
    for metric, (num, den) in METRICS.items():
        for name in ARMS:
            a = np.array([v[num] for v in raw[name]])
            b = np.array([v[den] for v in raw[name]]) if den else np.ones(n)
            value, impact = estimates(a, b)
            u = se(impact) if impact is not None else None
            r = u / value if u is not None and value > 0 and u > value * 1e-12 else None
            fom = 1 / (cpu[name] * r * r) if r is not None else None
            boot = bootstrap_fom(a, b, weights, cpu[name])
            if name == "analogue":
                baseline, ref_impact, ref_fom, ref_boot, ref_r = (
                    value,
                    impact,
                    fom,
                    boot,
                    r,
                )
            delta = unc = gain = lo = hi = None
            if value is not None and baseline:
                delta = 100 * (value / baseline - 1)
                unc = 100 * se(impact - value / baseline * ref_impact) / baseline
            if fom and ref_fom:
                gain = fom / ref_fom
                ok = np.isfinite(boot) & np.isfinite(ref_boot)
                if n >= 8 and ok.mean() >= 0.95:
                    lo, hi = np.percentile(boot[ok] / ref_boot[ok], [2.5, 97.5])
            rows.append(
                {
                    "metric": metric,
                    "arm": name,
                    "unit": "ratio" if den else "Gy/record",
                    "estimate": value,
                    "u": u,
                    "relative_se_pct": 100 * r if r else None,
                    "delta_pct": delta,
                    "paired_se_pct": unc,
                    "cpu_s": cpu[name],
                    "cpu_vs_analogue": cpu[name] / cpu["analogue"],
                    "relative_variance_reduction": (ref_r / r) ** 2
                    if ref_r and r
                    else None,
                    "fom": fom,
                    "fom_vs_analogue": gain,
                    "fom_low_95": lo,
                    "fom_high_95": hi,
                }
            )
    return rows


def read_run(out, w):
    raw = []
    pdd = []
    profiles = {d: [] for d in DEPTHS}
    records = []
    sources = []
    for i in range(w.njobs):
        f = directory(out, i)
        with np.load(check_job(w, out, i), allow_pickle=False) as store:
            dose = store["dose"]
            if dose.shape != w.shape or not np.isfinite(dose).all() or np.any(dose < 0):
                raise ValueError(f"Invalid water grid in {f}")
            scores, central, lines = observe(w, dose)
        raw.append(scores)
        pdd.append(central)
        for d in DEPTHS:
            profiles[d].append(lines[d])
        source = read_json(f / "completed.json")["source"]
        sources.append(source)
        stats = native_stats((f / "engine.log").read_text(errors="replace"), w)
        records.append(
            dict(
                arm=out.name,
                job=i + 1,
                part=w.job(i)[0].beam.part,
                start=source["start_record"],
                stop=source["stop_record"],
                slice_sha256=source["slice_sha256"],
                seed_1=w.seeds(i)[0],
                seed_2=w.seeds(i)[1],
                **stats,
                **scores,
            )
        )
    timing = {k: sum(r[k] for r in records) for k in stats}
    job_clocks = [r["cpu_s"] for r in records]
    timing.update(
        cpu_s_min=min(job_clocks),
        cpu_s_median=float(np.median(job_clocks)),
        cpu_s_max=max(job_clocks),
        arm=out.name,
        split=w.vr[0],
        xcse=w.vr[1],
        records_per_cpu_s=timing["records"] / timing["cpu_s"],
    )
    if (w.vr[0] > 1 and timing["split_records"] == 0) or (
        w.vr[1] > 1 and timing["enhanced_events"] == 0
    ):
        raise ValueError(
            f"No selected events for a requested technique in {out.name}. Increase sampling or inspect geometry."
        )
    return sources, records, raw, timing, np.stack(pdd), profiles


def curve_estimate(jobs, den):
    if np.count_nonzero(den) < 2:
        return np.full(jobs.shape[1], np.nan), np.full_like(jobs, np.nan)
    q = 100 * jobs.mean(0) / den.mean()
    influence = (100 * jobs - q[None, :] * den[:, None]) / den.mean()
    influence[:, np.count_nonzero(jobs, axis=0) < 2] = np.nan
    return q, influence


def comparisons(w, pdd, profiles):
    """Use the same fixed scoring volumes in every arm, even in noisy buildup."""
    rows = []
    lines = {}
    for key, d in [("pdd", 0)] + [(a, d) for d in DEPTHS for a in ("x", "y")]:
        for name in ARMS:
            if key == "pdd":
                axis = centers(w.depth)
                z, wz = window(w.depth, 15, 8)
                jobs = pdd[name]
                ref = jobs[:, z] @ wz
            else:
                axis = centers(w.xy)
                jobs = np.stack([v[int(key == "y")] for v in profiles[name][d]])
                ref = np.array([v[2] for v in profiles[name][d]])
            val, impact = curve_estimate(jobs, ref)
            if name == "analogue":
                base, base_impact = val, impact
            delta = val - base
            u = se(impact)
            ud = se(impact - base_impact)
            lines[key, d, name] = (axis, val, u, delta, ud)
            for pos, v, e, b, eb in zip(axis, val, u, delta, ud):
                rows.append(
                    {
                        "kind": key,
                        "arm": name,
                        "depth_mm": d or pos,
                        "position_mm": pos if d else 0,
                        "pct": v if np.isfinite(v) else None,
                        "u_pp": e if np.isfinite(e) else None,
                        "delta_pp": b if np.isfinite(b) else None,
                        "paired_se_pp": eb if np.isfinite(eb) else None,
                    }
                )
    return rows, lines


def convergence(jobs, parts):
    """Cumulative prefixes with a balanced contribution from each part."""
    rows = []
    for k in ARMS:
        data = [j for j in jobs if j["arm"] == k]
        m = len(data) // parts
        checkpoints = (
            np.unique(np.linspace(min(m, max(2, 4 // parts)), m, min(m, 24), dtype=int))
            * parts
        )
        for n in checkpoints:
            subset = data[:n]
            for metric in ("CAX 100", "D100 / D15"):
                num, den = METRICS[metric]
                a = np.array([v[num] for v in subset])
                b = np.array([v[den] for v in subset]) if den else np.ones(n)
                value, impact = estimates(a, b)
                u = se(impact) if impact is not None else None
                rows.append(
                    {
                        "arm": k,
                        "metric": metric,
                        "jobs": int(n),
                        "records": sum(j["records"] for j in subset),
                        "cpu_s": sum(j["cpu_s"] for j in subset),
                        "estimate": value,
                        "u": u,
                        "relative_se_pct": 100 * u / value if value and u else None,
                    }
                )
    return rows


def peak_rows(w, pdd):
    """Report fitted maxima separately from fixed-depth efficiency metrics."""
    axis = centers(w.depth)
    rows = []
    for arm in ARMS:
        a = pdd[arm]
        best = int(np.argmax(a.mean(0)))
        fit = estimate(axis, a, len(w.studies))
        info = fit.summary if fit else {}
        bounds = info.get("percentile_95_mm", [None, None])
        value, unc = Curve(axis, a, best, peak=fit).values([100.0])
        ok = fit is not None and np.isfinite(unc[0])
        rows.append(
            {
                "arm": arm,
                "sampled_dmax_mm": float(axis[best]) if a.any() else None,
                "fitted_dmax_mm": info.get("dmax_mm"),
                "u_dmax_mm": info.get("u_dmax_mm"),
                "dmax_lower_95_mm": bounds[0],
                "dmax_upper_95_mm": bounds[1],
                "boundary_fraction": info.get("boundary_fraction"),
                "sampled_peak_selection_excess_pct": info.get(
                    "sampled_peak_selection_excess_pct"
                ),
                "fitted_peak_selection_excess_pct": info.get(
                    "fitted_peak_selection_excess_pct"
                ),
                "pdd100_fitted_pct": float(value[0]) if ok else None,
                "u_pdd100_fitted_pp": float(unc[0]) if ok else None,
            }
        )
    return rows


def report(out):
    from .water_benchmark_plot import plots

    runs, meta = check_suite(out)
    w = runs["analogue"]
    if len({digest(out / name / "engine.json") for name in ARMS}) != 1:
        raise ValueError("Different benchmark engines")
    jobs = []
    raw, times, pdd, profiles = {}, {}, {}, {}
    for name in ARMS:
        src, j, raw[name], times[name], pdd[name], profiles[name] = read_run(
            out / name, runs[name]
        )
        if name == "analogue":
            baseline = src
        if src != baseline:
            raise ValueError(f"Unpaired phase-space slices in {name}")
        jobs.extend(j)
    metrics = metric_rows(
        raw, {k: t["cpu_s"] for k, t in times.items()}, len(w.studies)
    )
    points, lines = comparisons(w, pdd, profiles)
    target = out / "report"
    target.mkdir(exist_ok=True)
    peaks = peak_rows(w, pdd)
    table(target / "peak-comparison.csv", peaks)
    trace = convergence(jobs, len(w.studies))
    table(target / "convergence.csv", trace)
    table(target / "jobs.csv", jobs)
    table(target / "timing.csv", list(times.values()))
    table(target / "efficiency.csv", metrics)
    table(target / "curves.csv", points)
    result = {
        "schema": "dosimetry.water_efficiency.v1",
        "research_only": True,
        "generated_fixture": meta["generated_fixture"],
        "parts": w.parts,
        "jobs_per_arm": w.njobs,
        "records_per_arm": w.njobs * w.study.histories,
        "pitch_mm": w.pitch,
        "dz_mm": w.dz,
        "source_sha256": [s.beam.sha256 for s in w.studies],
        "field_at_sad_mm": list(w.study.beam.field.jaws_mm),
        "engine_sha256": digest(out / "analogue" / "engine.json"),
        "timing": times,
        "metrics": metrics,
        "peaks": peaks,
        "caveats": [
            "Approximate SE over matched record slices. Original primary grouping and latent variance are unknown.",
            "CPU is summed native transport time. FOM confidence limits use paired within-part job resampling with fixed CPU.",
            "Depth curves use a fixed 15 mm slab. The fitted dmax is available in the separate water-study report.",
            "Empty or degenerate estimates have no efficiency. Inspect paired differences before selecting a method.",
            "Few jobs. FOM rankings can be unstable."
            if w.njobs < 20
            else "Intervals are exploratory and pointwise.",
        ],
    }
    write_json(target / "summary.json", result)
    plots(target, result, lines, trace)
    for row in metrics:
        if row["metric"] == "CAX 100" and row["fom"]:
            print(
                f"{row['arm']:10} | CAX 100 mm | {row['relative_se_pct']:.2f}% SE | {row['cpu_s']:.1f} CPU s | FOM {row['fom']:.4g}"
            )
    return result
