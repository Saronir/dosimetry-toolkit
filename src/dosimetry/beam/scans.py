"""One normalized CSV for a single beam, water surface and CAX at zero."""

import csv
import math
from collections import defaultdict

import numpy as np

from .reference import number

HEADER = [
    "machine_id",
    "beam_id",
    "kind",
    "field_x_mm",
    "field_y_mm",
    "depth_mm",
    "position_mm",
    "value",
]


def read_scans(path, beam):
    curves = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        if next(reader, None) != HEADER:
            raise ValueError("Expected columns " + ",".join(HEADER))
        for row in reader:
            if len(row) != len(HEADER) or row[:2] != [
                beam.get("machine_id"),
                beam.get("beam_id"),
            ]:
                raise ValueError(f"Wrong beam or malformed row {reader.line_num}")
            kind = row[2]
            fx, fy, depth, pos, value = map(float, row[3:])
            number(fx, "field x (mm)")
            number(fy, "field y (mm)")
            number(depth, "depth (mm)", -math.inf)
            number(pos, "position (mm)", -math.inf)
            number(value, "relative dose", -math.inf)
            if min(depth, value) < 0:
                raise ValueError("Negative depth or dose")
            if kind == "pdd" and pos == 0 and value <= 100:
                key, coord = (kind, fx, fy, 0.0), depth
            elif (
                kind in ("profile_x", "profile_y")
                and depth > 0
                or kind == "output_factor"
                and depth == 100
                and pos == 0
                and value > 0
            ):
                key, coord = (kind, fx, fy, depth), pos
            else:
                raise ValueError(f"Invalid scan convention on row {reader.line_num}")
            curves[key].append((coord, value))
    if not curves:
        raise ValueError("Empty measurement table")
    for key, points in curves.items():
        points.sort()
        x, y = zip(*points)
        if len(set(x)) != len(x):
            raise ValueError(f"Duplicate sample for {key}")
        if key[0] == "output_factor":
            if key[1:3] == (100.0, 100.0) and y[0] != 1.0:
                raise ValueError("Reference output factor must equal one")
        elif key[0] == "pdd":
            if len(x) < 2 or max(y) != 100.0:
                raise ValueError(
                    "PDD must include its normalized maximum of 100 percent"
                )
        elif not (x[0] < 0 < x[-1] and 0 in x and y[x.index(0)] == 100.0):
            raise ValueError("Profiles must span and include CAX at 100 percent")
    return dict(curves)


def interpolate(axis, x):
    if not axis[0] <= x <= axis[-1]:
        raise ValueError(f"{x} outside voxel centres, no extrapolation")
    i = int(np.searchsorted(axis, x))
    if axis[i] == x:
        return [(i, 1.0)]
    weight = (x - axis[i - 1]) / (axis[i] - axis[i - 1])
    return [(i - 1, 1 - weight), (i, weight)]


def sample(grid, x_mm, y_mm, depth_mm):
    """Trilinear interpolation at voxel centres in static, homogeneous water."""
    axes = grid.centers
    xyz = (x_mm / 10, y_mm / 10, grid.z[0] + depth_mm / 10)
    ix, iy, iz = [interpolate(a, b) for a, b in zip(axes, xyz)]
    return float(
        sum(grid.dose[k, j, i] * u * v * w for i, u in ix for j, v in iy for k, w in iz)
    )


def compare(grid, curves, scale):
    """Compare only 10 x 10 cm scans. PDD normalized to sampled CAX maximum."""
    rows = []
    for (kind, fx, fy, depth), points in curves.items():
        if (fx, fy) != (100.0, 100.0) or kind == "output_factor":
            continue
        if kind == "pdd":
            norm = max(sample(grid, 0, 0, d) for d, _ in points)
        else:
            norm = sample(grid, 0, 0, depth)
        if norm <= 0:
            raise ValueError("Zero MC normalization")
        for position, measured in points:
            x = position if kind == "profile_x" else 0
            y = position if kind == "profile_y" else 0
            z = position if kind == "pdd" else depth
            score = sample(grid, x, y, z)
            mc = 100 * score / norm
            rows.append(
                {
                    "kind": kind,
                    "x_mm": x,
                    "y_mm": y,
                    "depth_mm": z,
                    "measured_pct": measured,
                    "mc_pct": mc,
                    "delta_pp": mc - measured,
                    "mc_Gy_per_MU": score * scale,
                }
            )
    return rows
