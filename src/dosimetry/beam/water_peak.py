"""Buildup fit with whole-job bootstrapping of peak selection and normalization."""

from dataclasses import dataclass

import numpy as np

GRID = np.arange(5.0, 45.01, 0.25)
BANDWIDTH = 13.0
DRAWS = 1500
SEED = 71951


def smoother(axis):
    """Local quadratic intercepts. Each row maps raw dose to a fitted value."""
    rows = []
    for point in GRID:
        z = (axis - point) / BANDWIDTH
        weight = np.maximum(1 - np.abs(z) ** 3, 0)
        root = weight**1.5
        design = np.column_stack((np.ones_like(z), z, z * z))
        if np.count_nonzero(root) < 3:
            raise ValueError("Insufficient scored bins in the buildup window")
        rows.append(np.linalg.pinv(design * root[:, None])[0] * root)
    return np.stack(rows)


def resampling(n, parts, draws=DRAWS):
    """Keep each input's contribution fixed. Jobs alternate between parts."""
    if n % parts or n // parts < 2:
        raise ValueError("Need at least two jobs per part")
    rng = np.random.default_rng(SEED)
    m = n // parts
    counts = rng.multinomial(m, np.full(m, 1 / m), size=(draws, parts))
    return counts.transpose(0, 2, 1).reshape(draws, n) / n


@dataclass
class Peak:
    summary: dict
    normalizer: np.ndarray
    weights: np.ndarray
    height: np.ndarray
    fitted: np.ndarray
    draw_depths: np.ndarray

    def uncertainty(self, values):
        # Interpolate each job first, then resample its numerator together
        # with the entire buildup corresponding to that same job.
        return np.std((self.weights @ values) / self.height[:, None], axis=0, ddof=1)


def estimate(axis, jobs, parts=1):
    basis = smoother(axis)
    by_job = jobs @ basis.T
    fit = by_job.mean(0)
    best = int(np.argmax(fit))
    active = np.count_nonzero(np.any(jobs[:, (axis >= 1) & (axis <= 58)] > 0, axis=1))
    if fit[best] <= 0 or active < 2:
        return None
    weights = resampling(len(jobs), parts)
    replicates = weights @ by_job
    indices = replicates.argmax(1)
    heights = replicates.max(1)
    good = heights > 0
    if good.mean() < 0.95:
        return None
    depths = GRID[indices[good]]
    raw = weights[good] @ jobs
    sampled_peak = jobs.mean(0).max()
    # The excess of a reselected maximum over the fixed argmax, averaged
    # over bootstrap draws, estimates the optimism of the peak dose.
    fixed = replicates[good, best]
    summary = {
        "method": "local quadratic with tricube weights",
        "search_mm": [float(GRID[0]), float(GRID[-1])],
        "step_mm": 0.25,
        "bandwidth_mm": BANDWIDTH,
        "bootstrap_seed": SEED,
        "draws": DRAWS,
        "valid_draws": int(good.sum()),
        "parts": parts,
        "dmax_mm": float(GRID[best]),
        "u_dmax_mm": float(depths.std(ddof=1)),
        "percentile_95_mm": np.percentile(depths, [2.5, 97.5]).tolist(),
        "boundary_fraction": float(np.mean((depths == GRID[0]) | (depths == GRID[-1]))),
        "peak_Gy_per_record": float(fit[best]),
        "u_peak_Gy_per_record": float(heights[good].std(ddof=1)),
        "fitted_peak_selection_excess_pct": float(
            100 * (heights[good] - fixed).mean() / fit[best]
        ),
        "sampled_peak_selection_excess_pct": float(
            100 * (raw.max(1) - raw[:, jobs.mean(0).argmax()]).mean() / sampled_peak
        ),
    }
    return Peak(summary, by_job[:, best], weights[good], heights[good], fit, depths)
