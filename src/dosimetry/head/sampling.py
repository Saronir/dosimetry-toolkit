"""Quadrature in delivered MU for the synthetic fixed-gantry head.

Every method uses the requested number of snapshots. Only the adaptive rule
changes the MU represented by each snapshot. No transport scores are used here.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass

import numpy as np

from .motion import PATTERNS, Delivery, trajectory

METHODS = ("uniform", "random", "stratified", "adaptive")
REFERENCE = "reference"
ALL = (*METHODS, REFERENCE)
PATTERN_NAMES = (*PATTERNS, "modulated")


def delivery(pattern, gap_mm=None):
    if gap_mm is not None:
        if pattern != "sweep" or not np.isfinite(gap_mm) or not 0 < gap_mm <= 20:
            raise ValueError("Use --gap-mm in (0, 20] for the sweep only")
        d = trajectory("sweep")
        d.tips[:] = d.tips.mean(axis=2, keepdims=True) + np.array([-0.5, 0.5]) * gap_mm
        return d.check()
    if pattern != "modulated":
        return trajectory(pattern)
    # Four groups of leaves, variable speed and aperture, one zero-MU move.
    t = np.array([0, 3, 6, 7, 10, 12.0])
    mu = np.array([0, 24, 60, 60, 82, 120.0])
    centre = np.array([-60, -25, -8, 5, 38, 60.0])
    scale = np.array([1, 0.72, 1.2, 0.8, 1.15, 1.0])
    widths = np.diff(trajectory("bands").tips[0], axis=-1)
    tips = centre[:, None, None] + scale[:, None, None] * widths * [-0.5, 0.5]
    return Delivery(t, mu, tips).check()


def _locate(d, mu):
    """Right-hand limit at an interior MU plateau. Never irradiate a hold."""
    i = np.searchsorted(d.mu, mu, side="right") - 1
    frac = (mu - d.mu[i]) / (d.mu[i + 1] - d.mu[i])
    return i, frac


class Opening:
    """Spatial integral of squared MU error over the 100 mm jaw square."""

    def __init__(self, d):
        self.d = d.check()
        # Each of rows 10:30 has the same 5 mm projected height inside the jaws.
        # Group identical leaf trajectories to make the search inexpensive.
        self.rows, counts = np.unique(d.tips[:, 10:30, :], axis=1, return_counts=True)
        self.weights = counts / counts.sum()

    def _residuals(self, mu, delta, extra_cuts=()):
        """Yield each distinct row and both limits of every affine residual."""
        i, f = _locate(self.d, mu)
        tips = self.rows[i] + f[:, None, None] * (self.rows[i + 1] - self.rows[i])
        for row, weight in enumerate(self.weights):
            knots = self.rows[:, row]
            apertures = tips[:, row]
            # Between every pair of breakpoints the exact opening is affine
            # and the sampled opening is constant. Collapse roundoff-only slivers.
            cuts = np.r_[-50.0, 50.0, knots.ravel(), apertures.ravel(), np.asarray(extra_cuts)]
            edges = np.unique(np.clip(cuts, -50, 50).round(10))
            x = (edges[1:] + edges[:-1]) / 2
            approx = np.zeros_like(x)
            for k, sign in ((0, 1), (1, -1)):
                order = np.argsort(apertures[:, k])
                j = np.searchsorted(apertures[order, k], x)
                approx += sign * np.r_[0.0, np.cumsum(delta[order])][j]
            # Evaluate each linear piece at its two one-sided limits. The
            # midpoint determines the side for a stationary tip exactly on a cut.
            exact = np.zeros((2, len(x)))
            bounds = np.stack((edges[:-1], edges[1:]))
            for a, b, dm in zip(knots, knots[1:], np.diff(self.d.mu)):
                if dm == 0:
                    continue
                for k, sign in ((0, 1), (1, -1)):
                    lo, hi = sorted((a[k], b[k]))
                    fraction = (x >= lo) if hi == lo else np.clip((bounds - lo) / (hi - lo), 0, 1)
                    exact += sign * dm * fraction
            yield weight, edges, approx - exact

    def error(self, mu, delta):
        mse = 0.0
        peak = 0.0
        for weight, edges, residual in self._residuals(mu, delta):
            u, v = residual
            mse += weight * (np.diff(edges) @ (u * u + u * v + v * v)) / 300
            peak = max(peak, float(np.max(abs(residual))))
        return float(np.sqrt(mse)), peak

    def profile_error(self, points):
        """Compare continuous and 5 mm averaged opening over the same central strip.

        Bins are centred at x = -40, -35, ..., 40 mm. This is an isocentre
        diagnostic only. No transport, depth scaling or penumbra is modelled.
        """
        mu = np.array([p["mu"] for p in points])
        delta = np.array([p["delta_mu"] for p in points])
        bins = np.arange(-42.5, 43.0, 5.0)
        local, binned = 0.0, 0.0
        for weight, edges, residual in self._residuals(mu, delta, bins):
            idx = np.searchsorted(edges, bins)
            core = slice(idx[0], idx[-1])
            u, v = residual
            dx = np.diff(edges)
            squared = dx * (u * u + u * v + v * v) / 3
            local += weight * squared[core].sum() / (bins[-1] - bins[0])
            integral = np.r_[0.0, np.cumsum(dx * (u + v) / 2)]
            averages = np.diff(integral[idx]) / np.diff(bins)
            binned += weight * np.mean(averages**2)
        return float(np.sqrt(local)), float(np.sqrt(binned))

    def adaptive_edges(self, n):
        """Minimize exact spatial RMS within a fixed snapshot budget.

        Try several global meshes before locally exchanging MU between
        neighbouring strata. Retain the uniform rule if no trial improves it.
        """
        d = self.d
        total = float(d.mu[-1])
        width = total / n
        best = np.linspace(0, total, n + 1)

        def cost(edges):
            return self.error((edges[:-1] + edges[1:]) / 2, np.diff(edges))[0]

        score = cost(best)
        if score <= 1e-10:
            return best
        trials = []
        # Try neighbouring lattice pitches without dropping/adding states.
        # The two end cells absorb the difference symmetrically.
        if n > 2:
            for shift in (-1, -0.5, 0.5, 1):
                inner = total / 2 + (np.arange(1, n) - n / 2) * total / (n + shift)
                trials.append(np.r_[0.0, inner, total])
        # Redistribute boundaries using motion visible through the jaws.
        dm = np.diff(d.mu)
        on = dm > 0
        motion = np.abs(np.diff(self.rows.clip(-50, 50), axis=0)).sum(axis=2) @ self.weights
        if motion[on].sum() > 0:
            for blend in (0.25, 0.5, 0.75):
                mass = (1 - blend) * dm[on] / total + blend * motion[on] / motion[on].sum()
                edges = np.interp(
                    np.arange(n + 1) / n, np.r_[0.0, np.cumsum(mass)], np.r_[0.0, d.mu[1:][on]]
                )
                edges[-1] = total
                trials.append(edges)
        # Include a knot-aligned candidate. Dwell-only deliveries then have
        # their exact MU weights whenever at least one state per dwell fits.
        if n >= on.sum():
            counts = np.ones(on.sum(), dtype=int)
            for _ in range(n - len(counts)):
                counts[np.argmax(dm[on] / counts)] += 1
            spans = zip(d.mu[:-1][on], d.mu[1:][on], counts)
            trials.append(
                np.r_[0.0, np.concatenate([np.linspace(a, b, k + 1)[1:] for a, b, k in spans])]
            )
        for edges in trials:
            value = cost(edges)
            if value < score - 1e-10:
                score, best = value, edges
        # Deterministic bounded coordinate search, with no transport feedback.
        for level in range(4):
            if score <= 1e-10:
                break
            step = width / (4 * 2**level)
            for j in range(1, n) if level % 2 == 0 else range(n - 1, 0, -1):
                old = best[j]
                for x in (old - step, old + step):
                    if best[j - 1] + width / 8 <= x <= best[j + 1] - width / 8:
                        edges = best.copy()
                        edges[j] = x
                        value = cost(edges)
                        if value < score - 1e-10:
                            score, best = value, edges
        return best


def sample(d, method, n, seed, *, adaptive=None):
    """One sample per stratum except for sorted IID random samples."""
    d.check()
    if method not in ALL or type(n) is not int or n < 1 or d.mu[-1] <= 0:
        raise ValueError("Invalid sampling method, state count or total MU")
    edges = np.linspace(0, d.mu[-1], n + 1)
    if method == "adaptive":
        edges = Opening(d).adaptive_edges(n) if adaptive is None else adaptive
    delta = np.diff(edges)
    if len(delta) != n or not np.all(delta > 0) or edges[0] != 0 or edges[-1] != d.mu[-1]:
        raise ValueError("Invalid MU partition")
    if method == "random":
        rng = np.random.Generator(np.random.PCG64(seed))
        mu = np.sort(rng.random(n)) * d.mu[-1]
    elif method in ("stratified", REFERENCE):
        rng = np.random.Generator(np.random.PCG64(seed))
        mu = edges[:-1] + rng.random(n) * delta
    else:
        mu = (edges[:-1] + edges[1:]) / 2
    mu = np.minimum(mu, np.nextafter(float(d.mu[-1]), 0.0))
    idx, f = _locate(d, mu)
    t = d.time[idx] + f * np.diff(d.time)[idx]
    return [
        {
            "interval": int(idx[k]),
            "fraction": float(f[k]),
            "time_s": float(t[k]),
            "mu": float(mu[k]),
            "delta_mu": float(delta[k]),
            "weight": float(delta[k] / d.mu[-1]),
        }
        for k in range(n)
    ]


def allocate(weights, budget):
    """Apportion all histories in blocks of ten, retaining positive states."""
    w = np.asarray(weights, float)
    if (
        w.ndim != 1
        or not w.size
        or not np.isfinite(w).all()
        or np.any(w <= 0)
        or abs(w.sum() - 1) > 1e-12
        or type(budget) is not int
        or budget % 10
        or budget < 10 * w.size
    ):
        raise ValueError("Need positive MU fractions and at least one 10-history block per state")
    target = (budget // 10) * w
    blocks = np.maximum(1, np.floor(target).astype(np.int64))
    # A minimum allocation to very small strata may require taking blocks back.
    while blocks.sum() > budget // 10:
        blocks[np.argmax(np.where(blocks > 1, blocks - target, -np.inf))] -= 1
    while blocks.sum() < budget // 10:
        blocks[np.argmax(target - blocks)] += 1
    if np.max(blocks) > 200_000_000:
        raise ValueError("More than 2 billion histories in a single EGSnrc job")
    return (blocks * 10).tolist()


@dataclass(frozen=True)
class Design:
    pattern: str = "bands"
    gap_mm: float | None = None
    states: int = 25
    budget: int = 1_200_000
    repeats: int = 4
    seed: int = 9101
    reference_states: int = 100
    reference_factor: int = 4

    def plan(self):
        if self.pattern not in PATTERN_NAMES:
            raise ValueError("Unknown synthetic pattern")
        if not all(
            type(v) is int for k, v in asdict(self).items() if k not in ("pattern", "gap_mm")
        ):
            raise ValueError("Counts and seed must be integers")
        if not 2 <= self.states <= 240 or not self.states < self.reference_states <= 1000:
            raise ValueError("Choose 2..240 states and a finer reference of at most 1000 states")
        if not 2 <= self.repeats <= 32 or not 1 <= self.reference_factor <= 100:
            raise ValueError("Use 2..32 repeats and reference factor 1..100")
        if not 1 <= self.seed <= 31327 - self.repeats + 1:
            raise ValueError("RANMAR first seed exceeds its range")
        if self.budget % 20 or not 20 * self.states <= self.budget <= 2_000_000_000:
            raise ValueError(
                "Budget must be a multiple of 20 with at least 20 histories per state, up to 2 billion"
            )
        if self.budget * self.reference_factor < 10 * self.reference_states:
            raise ValueError("Too few histories per reference state")
        d = delivery(self.pattern, self.gap_mm)
        model = Opening(d)
        adaptive = model.adaptive_edges(self.states)
        cases = []
        for r in range(self.repeats):
            for m, method in enumerate(ALL):
                ref = method == REFERENCE
                n = self.reference_states if ref else self.states
                budget = self.budget * (self.reference_factor if ref else 1)
                # Independent transport halves quantify conditional MC variance.
                halves = 1 if ref else 2
                code = PATTERN_NAMES.index(self.pattern) * len(ALL) + m
                key = [self.seed, code, r]
                pts = sample(d, method, n, key, adaptive=adaptive)
                weights = [p["weight"] for p in pts]
                hist = allocate(weights, budget // halves)
                rms, peak = model.error(
                    np.array([p["mu"] for p in pts]), np.array([p["delta_mu"] for p in pts])
                )
                jobs = []
                for half in range(halves):
                    for k, p in enumerate(pts):
                        # Reserve 1000 distinct second seeds per pattern/method.
                        jobs.append(
                            dict(
                                **p,
                                folder=f"part_{half + 1}_state_{k:04d}",
                                part=half + 1,
                                histories=hist[k],
                                ranmar=[self.seed + r, 1 + code * 1000 + half * n + k],
                            )
                        )
                if sum(j["histories"] for j in jobs) != budget:
                    raise ValueError("History allocation mismatch")
                cases.append(
                    {
                        "tag": f"{method}-r{r + 1:02d}",
                        "method": method,
                        "repeat": r + 1,
                        "states": n,
                        "histories": budget,
                        "parts": halves,
                        "sampling_seed": key,
                        "rms_mu": rms,
                        "peak_mu": peak,
                        "jobs": jobs,
                    }
                )
        return {
            "schema": "dosimetry.mlc_sampling.v1",
            "clinical_use": False,
            "design": asdict(self),
            "trajectory": {
                "time_s": d.time.tolist(),
                "mu": d.mu.tolist(),
                "tips_mm": d.tips.tolist(),
            },
            "comparison_histories": 4 * self.repeats * self.budget,
            "reference_histories": self.repeats * self.budget * self.reference_factor,
            "scores": sum(len(c["jobs"]) for c in cases),
            "cases": cases,
        }
