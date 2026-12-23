"""Finite apparent source and field-size diagnostics, separate from dose scoring."""

import numpy as np

from .collimation import EDGES, LAYERS
from .truebeam import SOURCE, _chunks

CENTERS = np.arange(-60, 61) * 0.05
BINS = np.r_[CENTERS - 0.025, CENTERS[-1] + 0.025]


def origins(work, n):
    """Use the rotated but untranslated native slice. No transport cuts."""
    hist = np.zeros((len(CENTERS),) * 2, dtype=np.int64)
    near = 0
    for rows in _chunks(work / (SOURCE + ".IAEAphsp"), 0, n):
        rows = rows[rows["type"] == 1]
        x, y, z, u, v = (rows[a].astype(float) for a in ("x", "y", "z", "u", "v"))
        w2 = 1 - u * u - v * v
        ok = w2 > 0
        xp, yp, zp = x[ok], y[ok], z[ok]
        w = np.sqrt(w2[ok])
        ux, uy = u[ok] / w, v[ok] / w
        # One cm radial acceptance at the uncollimated 100 cm plane.
        sel = np.hypot(xp + (100 - zp) * ux, yp + (100 - zp) * uy) <= 1.0
        near += int(sel.sum())
        sx = 10 * (xp - zp * ux)[sel]
        sy = 10 * (yp - zp * uy)[sel]
        hist += np.histogram2d(sx, sy, bins=(BINS, BINS))[0].astype(np.int64)
    return hist, near


def visible(field, sx, sy, x, y, depth):
    """Line-of-sight from apparent focal points to (x,y) at water depth.

    Project to the 1000 mm plane. Projected coordinates are linear in
    inverse distance so both faces and every crossed row boundary suffice.
    """
    p = 1000 / (1000 + depth)

    def project(source, pos, z):
        return p * pos + (1000 / z - p) * source

    x1, x2, y1, y2 = field.jaws_mm
    good = np.ones(np.broadcast(sx, sy, x, y).shape, bool)
    for name, s, pos, lo, hi in [("x_jaw", sx, x, x1, x2), ("y_jaw", sy, y, y1, y2)]:
        for z in LAYERS[name]:
            r = project(s, pos, z)
            good &= (r >= lo) & (r <= hi)
    if not good.any():
        return good
    a, b = LAYERS["mlc"]
    xa, xb = project(sx, x, a), project(sx, x, b)
    ya, yb = project(sy, y, a), project(sy, y, b)
    tips = np.asarray(field.tips_mm)
    if np.all(tips == tips[0]):
        lo, hi = tips[0]
        return (
            good
            & (hi > lo)
            & (np.minimum(xa, xb) >= lo)
            & (np.maximum(xa, xb) <= hi)
            & (np.minimum(ya, yb) >= EDGES[0])
            & (np.maximum(ya, yb) <= EDGES[-1])
        )
    xa, xb, ya, yb = np.broadcast_arrays(xa, xb, ya, yb)
    ra, rb = [np.searchsorted(EDGES, r, side="right") - 1 for r in (ya, yb)]
    for row, xx in ((ra, xa), (rb, xb)):
        lo, hi = tips[row.clip(0, 59)].T
        good &= (row >= 0) & (row < 60) & (hi > lo) & (xx >= lo) & (xx <= hi)
    # Test both neighbouring tips at each interior crossing, including
    # paths that enter one open row and leave through a different open row.
    changing = np.flatnonzero(good & (ra != rb))
    if changing.size:
        idx = changing
        for j in range(
            int(np.minimum(ra.flat[idx], rb.flat[idx]).min()) + 1,
            int(np.maximum(ra.flat[idx], rb.flat[idx]).max()) + 1,
        ):
            edge = EDGES[j]
            ii = idx[
                (np.minimum(ya.flat[idx], yb.flat[idx]) <= edge)
                & (np.maximum(ya.flat[idx], yb.flat[idx]) >= edge)
            ]
            cross = xa.flat[ii] + (xb.flat[ii] - xa.flat[ii]) * (edge - ya.flat[ii]) / (
                yb.flat[ii] - ya.flat[ii]
            )
            lo = max(tips[j - 1, 0], tips[j, 0])
            hi = min(tips[j - 1, 1], tips[j, 1])
            good.flat[ii] &= (hi > lo) & (lo <= cross) & (cross <= hi)
    return good


def occlusion(field, hist, seen, depths, coords):
    """Photon counts in the nominal 2 mm core plus 1 and 3 mm sensitivity."""
    i, j = np.nonzero(hist)
    sx, sy = CENTERS[i], CENTERS[j]
    r = np.hypot(sx, sy)
    counts = hist[i, j]
    weights = [counts * (r <= radius) for radius in (1, 2, 3)]
    totals = [int(t.sum()) for t in weights]
    core = totals[1]
    rows = []
    for depth in depths:
        for axis in ("x", "y"):
            for pos in coords:
                xx, yy = (pos, 0) if axis == "x" else (0, pos)
                v = visible(field, sx, sy, xx, yy, depth)
                blocked = [
                    int(t[~v].sum()) / n if n else None for t, n in zip(weights, totals)
                ]
                frac = blocked[1]
                if core < 100:
                    state = "insufficient_core"
                elif frac == 0:
                    state = "fully_visible_in_sample"
                elif frac == 1:
                    state = "fully_blocked_in_sample"
                else:
                    state = "partial_in_sample"
                rows.append(
                    {
                        "depth_mm": depth,
                        "axis": axis,
                        "position_mm": pos,
                        "blocked_core_1mm": blocked[0],
                        "blocked_core_2mm": frac,
                        "blocked_core_3mm": blocked[2],
                        "classification": state,
                    }
                )
    return rows, {
        "near_axis_photons": int(seen),
        "photons_in_1_2_3mm_cores": totals,
        "cax": [row for row in rows if row["axis"] == "x" and row["position_mm"] == 0],
        "method": "Apparent target origins of forward photons within a 10 mm radius at SAD. 0.05 mm bins. Count-weighted line of sight, no primary tags or attenuation.",
    }


def radius(tpr=None, dd10x=None):
    """AAPM TG-155 equations 7/8. Inputs must be independent beam-quality data."""
    if tpr is not None and dd10x is not None:
        raise ValueError("Supply only one beam quality index")
    if tpr is not None:
        if not 0.55 <= tpr <= 0.85:
            raise ValueError("Supply TPR20,10 as a fraction (0.55 to 0.85)")
        return 10 * (8.369 * tpr - 4.382), f"TPR20,10 = {tpr:g}"
    if dd10x is not None:
        if not 55 <= dd10x <= 90:
            raise ValueError("Supply photon-only %dd(10)x as a percent (55 to 90)")
        return 10 * (0.07797 * dd10x - 4.112), f"%dd(10)x = {dd10x:g}"
    return 12.0, "Nominal 6 MV flattened example, TG-155 Table II"


def clearance(field, depth, rect):
    """Minimum lateral clearance from a bounding rectangle to any obstruction."""
    a, b, c, d = rect
    k = 1 + depth / 1000
    x1, x2, y1, y2 = np.asarray(field.jaws_mm) * k
    margin = min(a - x1, x2 - b, c - y1, y2 - d, c - k * EDGES[0], k * EDGES[-1] - d)
    for (lo, hi), bot, top in zip(field.tips_mm, EDGES, EDGES[1:]):
        dx = max(0.0, min(a - lo * k, hi * k - b))
        dy = max(0.0, bot * k - d, c - top * k)
        margin = min(margin, np.hypot(dx, dy))
    return max(0.0, float(margin))


def dimensions(x, y):
    """Only use unique 20/50/80 percent crossings on each side of CAX."""
    result = {}
    for name, sign in (("left", -1), ("right", 1)):
        idx = np.flatnonzero(x * sign >= 0)[::sign]
        h = y[idx]
        for level in (20, 50, 80):
            below = np.flatnonzero((h[1:] <= level) & (h[:-1] > level))
            val = None
            crossings = int(np.count_nonzero((h[1:] <= level) != (h[:-1] <= level)))
            if below.size == 1 and crossings == 1:
                j = below[0]
                u, v = x[idx[j : j + 2]]
                val = u + (v - u) * (h[j] - level) / (h[j] - h[j + 1])
            result[f"{name}_{level}_mm"] = val
            if level == 50:
                result[f"{name}_crossings"] = crossings
        a, b = result[f"{name}_20_mm"], result[f"{name}_80_mm"]
        result[name + "_80_20_mm"] = (
            abs(a - b) if a is not None and b is not None else None
        )
    l, r = result["left_50_mm"], result["right_50_mm"]
    result["fwhm_mm"] = r - l if r is not None and l is not None else None
    return result


def screens(field, depth, dims, r, cube, width):
    from .a19 import CENTRE, sections

    body = sections()
    outer = max(max(s.bottom) for s in body)
    boxes = {
        "CAX": (0, 0, 0, 0),
        "PDD_ROI": (-width / 2, width / 2) * 2,
        "cube": (-cube / 2, cube / 2) * 2,
        "A19_body": (-CENTRE, body[-1].end - CENTRE, -outer, outer),
    }
    result = []
    for label, rect in boxes.items():
        geo = clearance(field, depth, rect)
        half = []
        for axis, lo, hi in zip("xy", rect[::2], rect[1::2]):
            dim = dims.get(axis)
            if dim and dim["left_crossings"] == dim["right_crossings"] == 1:
                half.extend([lo - dim["left_50_mm"], dim["right_50_mm"] - hi])
        nearest = min(half) if len(half) == 4 else None
        state = (
            "geometric_risk"
            if geo < r
            else "indeterminate"
            if nearest is None
            else "profile_risk"
            if nearest < r
            else "clearance_only"
        )
        result.append(
            {
                "depth_mm": depth,
                "region": label,
                "r_lcpe_mm": r,
                "min_geometric_clearance_mm": geo,
                "min_profile_clearance_mm": nearest,
                "screen": state,
            }
        )
    return result
