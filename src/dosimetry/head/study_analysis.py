"""Reference opening integrals and replicate statistics for the three built-in deliveries."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .motion import exposure, samples, trajectory
from .study import BASELINE

CENTRES = (-37.5, -12.5, 12.5, 37.5)
GAPS = (5, 10, 15, 20)


def _gap_integral(n, gap, x4):
    """Use integer endpoints in 1/(4n) mm. Ignore isolated edge points in spatial integrals."""
    mid = -240 * n + 240 * (2 * np.arange(n) + 1)
    left, right = mid - 2 * n * gap, mid + 2 * n * gap

    def count(x):
        return np.searchsorted(left, x, side="right") - np.searchsorted(right, x, side="right")

    limit = 200 * n
    boundaries = np.unique(np.clip(np.r_[-limit, left, right, limit], -limit, limit))
    # The count is constant from each lower edge up to the next edge.
    err = (120 * count(boundaries[:-1]) - gap * n) / n
    mse = np.average(err**2, weights=np.diff(boundaries))
    return float(mse), float(abs(err).max()), 120 * count(x4 * n) / n


def geometry_scan(pattern):
    """Integrate opening error over the entire jaw square, and independently test preview pixels."""
    d = trajectory(pattern)
    x4 = np.arange(-199, 200, 2)
    if pattern == "picket":
        expected = sum(
            mu * (np.abs(x4 - 4 * cx) < 10) for cx, mu in zip((-40, -20, 0, 20, 40), (10, 20, 40, 20, 10))
        )
        if not np.array_equal(exposure(d, x4 / 4, [0], samples(d, 24))[0], expected):
            raise ValueError("Beam-off motion contributed to the picket preview")
        return [dict(pattern=pattern, states=5, advance_mm=0.0, rms_mu=0.0, max_mu=0.0, pixel_rms_mu=0.0)]

    gaps = GAPS if pattern == "bands" else (10,)
    y = CENTRES if pattern == "bands" else (0.0,)
    exact = exposure(d, x4 / 4, y)
    if np.max(np.abs(exact - np.array(gaps)[:, None])) > 1e-10:
        raise ValueError("The analytic opening differs from the synthetic gap widths")
    rows = []
    for n in range(1, 241):
        measures = [_gap_integral(n, g, x4) for g in gaps]
        midpoint = exposure(d, x4 / 4, y, samples(d, n))
        if np.max(np.abs(midpoint - np.array([m[2] for m in measures]))) > 1e-10:
            raise ValueError(f"Pixel boundary disagreement for {pattern} at {n} steps")
        rows.append(
            dict(
                pattern=pattern,
                states=n,
                advance_mm=120 / n,
                rms_mu=float(np.sqrt(np.mean([m[0] for m in measures]))),
                max_mu=max(m[1] for m in measures),
                pixel_rms_mu=float(np.sqrt(np.mean((midpoint - exact) ** 2))),
            )
        )
    return rows


@dataclass
class Observation:
    voxel: np.ndarray
    sigma: np.ndarray
    x: np.ndarray
    profiles: np.ndarray


def observe(pattern, g):
    """Use a predetermined spatial sample, including zero scores. Axes in cm in .3ddose."""
    x, y, z = (10 * a for a in g.centers)
    ix, iy, iz = abs(x) <= 40 + 1e-7, abs(y) <= 40 + 1e-7, (z >= 20) & (z < 50)
    if not all(np.any(mask) for mask in (ix, iy, iz)):
        raise ValueError("The fixed water region is missing")
    region = g.dose[iz][:, iy][:, :, ix]
    sigma = region * g.rel_unc[iz][:, iy][:, :, ix]
    profile_masks = [np.ones(iy.sum(), bool)]
    if pattern == "bands":
        profile_masks = [abs(y[iy] - v) <= 7.5 + 1e-7 for v in CENTRES]
    if not all(np.any(mask) for mask in profile_masks):
        raise ValueError("A water profile has no samples")
    profiles = np.stack([region[:, mask, :].mean(axis=(0, 1)) for mask in profile_masks])
    if pattern == "picket":
        strips = np.isclose(x[ix] / 20, np.round(x[ix] / 20), atol=1e-8, rtol=0)
        region, sigma = region[:, :, strips], sigma[:, :, strips]
    if not region.size or not region.mean() > 0:
        raise ValueError("No signal in fixed water region")
    return Observation(region.ravel(), sigma.ravel(), x[ix], profiles)


def _rms(a):
    return float(np.sqrt(np.mean(np.square(a))))


def noise_metrics(items):
    """RMS one-run voxel SD divided by the grand mean in a fixed mask."""
    a = np.stack([r.voxel for r in items])
    mean = float(a.mean())
    if len(items) < 2 or mean <= 0:
        raise ValueError("Need at least two repeats with positive mean")
    factor = 100 / mean
    return dict(
        voxels=a.shape[1],
        mean_per_fluence=mean,
        zero_pct=100 * float((a == 0).mean()),
        empirical_pct=factor * _rms(a.std(axis=0, ddof=1)),
        reported_pct=factor * _rms(np.stack([r.sigma for r in items])),
        mean_cv_pct=factor * float(a.mean(axis=1).std(ddof=1)),
    )


def profile_stats(items):
    """Form a profile within each replicate before measuring uncertainty across repeats."""
    a = np.stack([r.profiles for r in items])
    return a.mean(axis=0), a.std(axis=0, ddof=1) / np.sqrt(len(items))


def compare_profiles(candidate, reference):
    a, sa = candidate
    b, sb = reference
    if a.shape != b.shape or _rms(b) <= 0:
        raise ValueError("Incompatible reference profile")
    scale = 100 / _rms(b)
    return dict(difference_pct=scale * _rms(a - b), noise_pct=scale * _rms(np.hypot(sa, sb)))


def analyse(design, observations):
    """Return tables of noise scaling, matched-budget contrasts and profile samples."""
    groups = {}
    cases = design.cases()
    if set(observations) != {c.tag for c in cases}:
        raise ValueError("Missing or unexpected replicate")
    x0 = observations[cases[0].tag].x
    for c in cases:
        data = observations[c.tag]
        if not np.array_equal(data.x, x0):
            raise ValueError("Profile axes differ")
        groups.setdefault((c.pattern, c.states, c.budget), []).append(data)
    history, temporal, profiles, slopes, by_gap = [], [], [], [], []
    for name in design.patterns():
        base = 5 if name == "picket" else BASELINE
        rows = []
        for n in (design.budget // 4, design.budget, 4 * design.budget):
            metrics = noise_metrics(groups[name, base, n])
            rows.append(dict(pattern=name, states=base, histories=n, repeats=design.repeats, **metrics))
        for row in rows:
            row["ideal_pct"] = rows[0]["empirical_pct"] * float(
                np.sqrt(rows[0]["histories"] / row["histories"])
            )
        history.extend(rows)
        noise = [row["empirical_pct"] for row in rows]
        slope = (
            float(np.polyfit(np.log([r["histories"] for r in rows]), np.log(noise), 1)[0])
            if min(noise) > 0
            else None
        )
        slopes.append(dict(pattern=name, slope=slope, reference_slope=-0.5))
        counts = (5,) if name == "picket" else design.steps
        ref = counts[-1]
        reference = profile_stats(groups[name, ref, design.budget])
        for n in counts:
            items = groups[name, n, design.budget]
            current = profile_stats(items)
            if n != ref:
                temporal.append(
                    dict(
                        pattern=name,
                        states=n,
                        reference_states=ref,
                        histories=design.budget,
                        repeats=design.repeats,
                        **compare_profiles(current, reference),
                    )
                )
            for band, (mean, se) in enumerate(zip(*current)):
                gap = GAPS[band] if name == "bands" else (10 if name == "sweep" else 5)
                if n != ref and name == "bands":
                    baseline = (reference[0][band], reference[1][band])
                    # A sparse reference can have no signal in a narrow gap.
                    # Leave undefined relative results empty in that case.
                    metrics = (
                        compare_profiles((mean, se), baseline)
                        if baseline[0].mean() > 0
                        else {"difference_pct": None, "noise_pct": None}
                    )
                    by_gap.append(
                        dict(
                            states=n,
                            reference_states=ref,
                            gap_mm=gap,
                            mean_per_fluence=float(mean.mean()),
                            reference_mean=float(baseline[0].mean()),
                            **metrics,
                        )
                    )
                for x, value, err in zip(x0, mean, se):
                    profiles.append(
                        dict(
                            pattern=name,
                            states=n,
                            gap_mm=gap,
                            x_mm=float(x),
                            mean_per_fluence=float(value),
                            se_per_fluence=float(err),
                        )
                    )
    return dict(history=history, temporal=temporal, profiles=profiles, slopes=slopes, by_gap=by_gap)
