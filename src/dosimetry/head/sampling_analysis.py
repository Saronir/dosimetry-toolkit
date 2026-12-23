"""Per-delivery profile errors and split-run variance for the sampling benchmark."""

from __future__ import annotations

import numpy as np

from .sampling import ALL, METHODS, REFERENCE, Opening, delivery
from .study_analysis import CENTRES, GAPS, observe


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def geometry_tables(plan):
    """Use one copy of the schedule, independent of the transport split."""
    cases, samples = [], []
    d = plan["design"]
    model = Opening(delivery(d["pattern"], d["gap_mm"]))
    for c in plan["cases"]:
        identity = {"method": c["method"], "repeat": c["repeat"]}
        points = c["jobs"][: c["states"]]
        local, binned = model.profile_error(points)
        cases.append(
            dict(
                **identity,
                states=c["states"],
                histories=c["histories"],
                rms_mu=c["rms_mu"],
                peak_mu=c["peak_mu"],
                core_rms_mu=local,
                binned_rms_mu=binned,
            )
        )
        for i, j in enumerate(points):
            samples.append(
                dict(
                    **identity,
                    state=i,
                    time_s=j["time_s"],
                    mu=j["mu"],
                    delta_mu=j["delta_mu"],
                    weight=j["weight"],
                    interval=j["interval"],
                    histories=j["histories"] * c["parts"],
                )
            )
    return {"geometry": cases, "samples": samples}


def contrast(profiles, half_differences, reference, *, stochastic):
    """Inputs start with the repeat dimension. The denominator is shared."""
    if (
        profiles.shape != reference.shape
        or half_differences.shape != profiles.shape
        or len(profiles) < 2
    ):
        raise ValueError("Incompatible repeat profiles")
    ref = reference.mean(axis=0)
    if rms(ref) <= 0:
        raise ValueError("Empty reference profile. Increase the history budget.")
    scale = 100 / rms(ref)
    n = len(profiles)
    var = profiles.var(axis=0, ddof=1)
    ref_var = reference.var(axis=0, ddof=1)
    # Var((A+B)/2 | schedule) = E[((A-B)/2)^2 | schedule].
    transport = scale * rms(half_differences)
    between = float(scale**2 * var.mean() - transport**2) if stochastic else 0.0
    return {
        "delivery_rmse_pct": scale * rms(profiles - ref),
        "mean_difference_pct": scale * rms(profiles.mean(axis=0) - ref),
        "combined_se_pct": float(scale * np.sqrt(np.mean(var + ref_var) / n)),
        "reference_se_pct": float(scale * np.sqrt(ref_var.mean() / n)),
        "transport_sd_pct": transport,
        "schedule_var_pct2": between,
        "schedule_sd_pct": float(np.sqrt(between)) if between >= 0 else None,
    }


def band_labels(design):
    pattern = design["pattern"]
    if pattern == "bands":
        return [f"{g} mm gap" for g in GAPS]
    if pattern == "modulated":
        return [f"Y = {y:g} mm" for y in CENTRES]
    if pattern == "picket":
        return ["Picket fence"]
    return [f"{design['gap_mm'] or 10:g} mm gap"]


def analyse(plan, results, geometry):
    """Process one volume at a time and retain only slab maps and profiles."""
    design = plan["design"]
    labels = band_labels(design)
    pattern = "bands" if design["pattern"] == "modulated" else design["pattern"]
    core = {m: [] for m in ALL}
    halves = {m: [] for m in METHODS}
    maps = {m: [] for m in ALL}
    deliveries = []
    ref_axes = None
    for c, (grid, parts, seconds) in results:
        if (
            len(deliveries) >= len(plan["cases"])
            or c["tag"] != plan["cases"][len(deliveries)]["tag"]
        ):
            raise ValueError("Unexpected repeat")
        if ref_axes is None:
            ref_axes = grid.centers
        if any(not np.array_equal(a, b) for a, b in zip(ref_axes, grid.centers)):
            raise ValueError("Scoring axes differ across deliveries")
        m = c["method"]
        obs = observe(pattern, grid)
        core[m].append(obs.profiles)
        if m != REFERENCE:
            a, b = (observe(pattern, half).profiles for half in parts)
            halves[m].append((a - b) / 2)
        z = 10 * ref_axes[2]
        maps[m].append(grid.dose[(z >= 20) & (z < 50)].mean(axis=0))
        deliveries.append(
            {
                "method": m,
                "repeat": c["repeat"],
                "histories": c["histories"],
                "states": c["states"],
                "jobs": len(c["jobs"]),
                "summed_job_seconds": seconds,
                "mean_per_fluence": float(obs.voxel.mean()),
            }
        )
    if len(deliveries) != len(plan["cases"]):
        raise ValueError("Incomplete set of transport repeats")
    profiles = {m: np.stack(v) for m, v in core.items()}
    ref = profiles[REFERENCE]
    if rms(ref.mean(axis=0)) <= 0:
        raise ValueError("Empty reference profile. Increase the history budget.")
    comparison, by_band, curves = [], [], []
    for row in deliveries:
        a = profiles[row["method"]][row["repeat"] - 1]
        if row["method"] == REFERENCE:
            row["difference_pct"] = None
        else:
            row["difference_pct"] = 100 * rms(a - ref.mean(axis=0)) / rms(ref.mean(axis=0))
    for m in ALL:
        a = profiles[m]
        for band, label in enumerate(labels):
            p = a[:, band]
            for x, mean, sem in zip(obs.x, p.mean(axis=0), p.std(axis=0, ddof=1) / np.sqrt(len(p))):
                curves.append(
                    {
                        "method": m,
                        "band": label,
                        "x_mm": float(x),
                        "mean_per_fluence": float(mean),
                        "se_per_fluence": float(sem),
                    }
                )
        if m == REFERENCE:
            continue
        b = np.stack(halves[m])
        stochastic = m in ("random", "stratified")
        qs = [c for c in geometry if c["method"] == m]
        times = [row["summed_job_seconds"] for row in deliveries if row["method"] == m]
        comparison.append(
            dict(
                method=m,
                states=design["states"],
                repeats=design["repeats"],
                histories_per_repeat=design["budget"],
                total_histories=sum(c["histories"] for c in qs),
                summed_job_seconds=sum(times),
                geometry_rms_mu=rms([c["rms_mu"] for c in qs]),
                geometry_peak_mu=max(c["peak_mu"] for c in qs),
                core_rms_mu=rms([c["core_rms_mu"] for c in qs]),
                binned_rms_mu=rms([c["binned_rms_mu"] for c in qs]),
                **contrast(a, b, ref, stochastic=stochastic),
            )
        )
        for band, label in enumerate(labels):
            by_band.append(
                dict(
                    method=m,
                    band=label,
                    **contrast(a[:, band], b[:, band], ref[:, band], stochastic=stochastic),
                )
            )
    water = dict(
        x_mm=10 * ref_axes[0],
        y_mm=10 * ref_axes[1],
        **{m: np.mean(v, axis=0) for m, v in maps.items()},
    )
    return {
        "comparison": comparison,
        "by_band": by_band,
        "profiles": curves,
        "deliveries": deliveries,
    }, water
