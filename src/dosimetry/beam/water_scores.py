"""Volume-weighted water observables, resampled jointly within each source slice."""

from dataclasses import dataclass
from itertools import pairwise

import numpy as np

from .a19 import CENTRE, VOLUME, sections
from .water_peak import Peak


def centers(edges):
    return (edges[:-1] + edges[1:]) / 2


def window(edges, center, width):
    """Piecewise-constant dose, weights proportional to geometric overlap."""
    lo, hi = center - width / 2, center + width / 2
    if not np.isfinite([lo, hi]).all() or width <= 0 or lo < edges[0] or hi > edges[-1]:
        raise ValueError(f"Window {lo:g} to {hi:g} mm outside the water grid")
    length = np.maximum(0, np.minimum(edges[1:], hi) - np.maximum(edges[:-1], lo))
    nz = np.flatnonzero(length)
    keep = slice(nz[0], nz[-1] + 1)
    return keep, length[keep] / length.sum()


def active_volume(w, depth):
    """Integrate water voxels in the A19 air space (axis +x, collector excluded).

    Split at axial voxel boundaries. Gauss quadrature along the axis,
    midpoint sampling in radius squared and periodic sampling in azimuth.
    """
    if not 3.05 <= depth <= 296.95:
        raise ValueError("Active volume extends beyond the water")
    x = w.xy
    z = w.depth
    weights = {}
    nodes, gauss = np.polynomial.legendre.leggauss(4)
    theta = (np.arange(192) + 0.5) * (2 * np.pi / 192)
    unit = np.sqrt((np.arange(64) + 0.5) / 64)[:, None]
    ct, st = np.cos(theta), np.sin(theta)
    for layer in sections():
        if "air" not in layer.media:
            continue
        j = layer.media.index("air")
        a, b = layer.start - CENTRE, layer.end - CENTRE
        for lo, hi in pairwise([a, *x[(x > a) & (x < b)], b]):
            ix = np.searchsorted(x, (lo + hi) / 2) - 1
            for node, q in zip(nodes, gauss):
                f = ((lo + hi + node * (hi - lo)) / 2 - a) / (b - a)
                rr = (1 - f) * np.array(layer.top) + f * np.array(layer.bottom)
                inner2 = rr[j - 1] ** 2 if j else 0.0
                area = rr[j] ** 2 - inner2
                radial = np.sqrt(inner2 + unit**2 * area)
                iy = np.searchsorted(x, radial * ct) - 1
                iz = np.searchsorted(z, depth + radial * st) - 1
                ids, n = np.unique(
                    np.ravel_multi_index((iz, iy, ix), w.shape), return_counts=True
                )
                dv = q * (hi - lo) / 2 * np.pi * area / iy.size
                for k, count in zip(ids, n):
                    weights[k] = weights.get(k, 0.0) + count * dv
    if not np.isclose(sum(weights.values()), VOLUME, rtol=1e-10):
        raise ValueError("A19 scoring volume mismatch")
    return np.array(list(weights)), np.array(list(weights.values())) / VOLUME


class Extract:
    """Build small linear operators once, stream one full dose grid at a time."""

    def __init__(self, w, depths, width, slab):
        self.roi = window(w.xy, 0, width)
        self.cube = window(w.xy, 0, w.study.cube_mm)
        self.slabs = {d: window(w.depth, d, slab) for d in depths}
        self.masks = {
            d: (window(w.depth, d, w.study.cube_mm), active_volume(w, d))
            for d in sorted(set(depths) | {100.0})
            if 3.05 <= d <= 296.95
        }

    def __call__(self, dose):
        t, wt = self.roi
        result = {("pdd", 0): np.einsum("zyx,y,x->z", dose[:, t, t], wt, wt)}
        for d, (z, wz) in self.slabs.items():
            result["square", d] = np.einsum("zyx,z,y,x->", dose[z, t, t], wz, wt, wt)
            result["profile_x", d] = np.einsum("zyx,z,y->x", dose[z, t, :], wz, wt)
            result["profile_y", d] = np.einsum("zyx,z,x->y", dose[z, :, t], wz, wt)
        t, wt = self.cube
        for d, ((z, wz), (idx, frac)) in self.masks.items():
            cube = np.einsum("zyx,z,y,x->", dose[z, t, t], wz, wt, wt)
            result["mask", d] = np.array([cube, dose.ravel()[idx] @ frac])
        return result


def se(rows):
    return np.std(rows, axis=0, ddof=1) / np.sqrt(len(rows))


def ratio(a, b):
    """Ratio of pooled means. Paired first-order SE across equal-size slices."""
    mu = b.mean(axis=0)
    if np.any(mu <= 0):
        return None, None
    q = a.mean(axis=0) / mu
    return q, se((a - q * b) / mu)


@dataclass
class Curve:
    axis: np.ndarray
    jobs: np.ndarray
    anchor: int
    square: np.ndarray | None = None
    peak: Peak | None = None

    @property
    def reference(self):
        if self.peak is not None:
            return self.peak.normalizer
        if self.square is not None:
            return self.square
        return self.jobs[:, self.anchor]

    def values(self, points=None):
        a = self.jobs
        if points is not None:
            if np.min(points) < self.axis[0] or np.max(points) > self.axis[-1]:
                raise ValueError("Comparison outside scored voxel centers")
            a = np.stack([np.interp(points, self.axis, row) for row in a])
        q, u = ratio(a, self.reference[:, None])
        if q is None:
            return np.full(a.shape[1], np.nan), np.full(a.shape[1], np.nan)
        # Retain all zeros in pooled means, but do not show a degenerate
        # standard error when fewer than two jobs contribute.
        sparse = (np.count_nonzero(a, axis=0) < 2) | (
            np.count_nonzero(self.reference) < 2
        )
        if self.peak is not None:
            u = self.peak.uncertainty(a)
        return 100 * q, np.where(sparse, np.nan, 100 * u)

    def rows(self, key):
        pct, u = self.values()
        for j, (x, dose, sigma, val, err) in enumerate(
            zip(self.axis, self.jobs.mean(0), se(self.jobs), pct, u)
        ):
            yield {
                "kind": key[0],
                "depth_mm": key[1] if key[1] else x,
                "position_mm": x if key[1] else 0.0,
                "Gy_per_record": dose,
                "u_Gy_per_record": sigma
                if np.count_nonzero(self.jobs[:, j]) >= 2
                else None,
                "mc_pct": val if np.isfinite(val) else None,
                "u_pct_pp": err if np.isfinite(err) else None,
                "nonzero_jobs": int(np.count_nonzero(self.jobs[:, j])),
            }


def xy_difference(curves, depth):
    """Difference of the two normalized profiles, with shared-slice covariance."""
    cx, cy = (curves["profile_" + a, depth] for a in "xy")

    def estimate(c):
        b = c.reference[:, None]
        val, uncertainty = c.values()
        impact = (
            (100 * c.jobs - val * b) / b.mean()
            if b.mean() > 0
            else np.full_like(c.jobs, np.nan)
        )
        impact[:, ~np.isfinite(uncertainty)] = np.nan
        return val, impact

    x, dx = estimate(cx)
    y, dy = estimate(cy)
    return cx.axis, x - y, se(dx - dy)


def volume_scores(depth, jobs):
    a, b = jobs.T
    q, u = ratio(a, b)
    if min(np.count_nonzero(a), np.count_nonzero(b)) < 2:
        q = u = None
    return {
        "depth_mm": depth,
        "cube_Gy_per_record": a.mean(),
        "mask_Gy_per_record": b.mean(),
        "cube_over_mask": q,
        "u_cube_over_mask": u,
        "nonzero_cube_jobs": int(np.count_nonzero(a)),
        "nonzero_mask_jobs": int(np.count_nonzero(b)),
    }


def current_scores(w, current):
    """Energy carried by e-/e+ through four lateral faces. Exclude end caps."""
    rows = []
    group = max(1, round(10 / w.dz))
    faces = {
        "-x": [0],
        "+x": [1],
        "-y": [2],
        "+y": [3],
        "x": [0, 1],
        "y": [2, 3],
        "all": [0, 1, 2, 3],
    }
    for k in range(0, w.shape[0], group):
        stop = min(k + group, w.shape[0])
        layer = current[:, k:stop].sum(1)
        for i in range(3):
            for axis, sel in faces.items():
                val = layer[:, i, sel].sum(axis=1)
                incoming, outgoing = val[:, :, 0].T
                ni, no = val[:, :, 1].sum(0).astype(int)
                total = incoming + outgoing
                net = outgoing - incoming
                q, u = ratio(net, total)
                # Sparse or one-sided data can give a spuriously zero SE.
                sparse = (
                    min(ni, no) < 10
                    or len(total) < 4
                    or np.count_nonzero(total) < 4
                    or not u
                )
                state = (
                    "sparse"
                    if sparse
                    else (
                        "net_out"
                        if q > 2 * u
                        else "net_in"
                        if q < -2 * u
                        else "unresolved"
                    )
                )
                rows.append(
                    {
                        "z_start_mm": w.depth[k],
                        "z_end_mm": w.depth[stop],
                        "width_mm": w.pitch * (2 * i + 1),
                        "faces": axis,
                        "in_crossings": ni,
                        "out_crossings": no,
                        "in_MeV_per_record": incoming.mean() / w.study.histories,
                        "out_MeV_per_record": outgoing.mean() / w.study.histories,
                        "net_MeV_per_record": net.mean() / w.study.histories,
                        "u_net_MeV_per_record": se(net) / w.study.histories
                        if np.count_nonzero(total) >= 2
                        else None,
                        "net_over_sum": q,
                        "u_net_over_sum": None if sparse else u,
                        "diagnostic": state,
                    }
                )
    return rows
