"""Synthetic beam model. Distances along the beam are measured from the focal plane."""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from ..spectrum import illustrative


def default_model():
    """Unmeasured source and generic focused collimators. All linear inputs are mm."""
    energy, prob = illustrative()
    edges = list(range(-100, 101, 5))
    wide = [[-80, 80] for _ in edges[:-1]]
    # Five off-centre steps make 90-degree rotation and handedness unambiguous.
    stair = []
    for y in edges[:-1]:
        if -40 <= y < -20:
            stair.append([-20, 45])
        elif -20 <= y < 0:
            stair.append([-5, 45])
        elif 0 <= y < 15:
            stair.append([10, 45])
        elif 15 <= y < 30:
            stair.append([10, 30])
        elif 30 <= y < 40:
            stair.append([10, 20])
        else:
            stair.append([0, 0])

    def field(jaws, tips, angle=0):
        return dict(jaws_mm=list(jaws), tips_mm=[row[:] for row in tips], collimator_deg=angle)

    square = [-50, 50, -50, 50]
    return {
        "schema": "dosimetry.synthetic_head.v1",
        "sad_mm": 1000,
        "source": {
            "radius_mm": 0.6,
            "target_half_width_mm": 80,
            "energy_edges_MeV": energy.tolist(),
            "bin_probabilities": prob.tolist(),
        },
        "primary": {"z_mm": [100, 200], "projected_radius_mm": 90, "outer_radius_mm": 55},
        "y_jaw_z_mm": [290, 350],
        "x_jaw_z_mm": [370, 430],
        "mlc_z_mm": [480, 540],
        "block_half_width_mm": 100,
        "leaf_edges_mm": edges,
        "water": {"ssd_mm": 1000, "nxy": 49, "nz": 40, "pitch_mm": 5, "dz_mm": 5},
        "fields": {
            "open": field(square, wide),
            "offset": field([-10, 50, -40, 20], wide),
            "stair": field(square, stair),
            "rotated": field(square, stair, 90),
            "closed": field(square, [[0, 0] for _ in edges[:-1]]),
        },
    }


def _numbers(value, shape, label):
    raw = np.asarray(value)
    if raw.dtype.kind not in "iuf" or raw.shape != shape or not np.all(np.isfinite(raw)):
        raise ValueError(f"Expected finite numeric values for {label} with shape {shape}")
    return raw.astype(float)


def _keys(obj, reference, label):
    if not isinstance(obj, dict) or set(obj) != set(reference):
        raise ValueError(f"Invalid {label} keys. Expected {sorted(reference)}")


def _scalar(obj, key, low, high):
    v = float(_numbers(obj[key], (), key))
    if not low <= v <= high:
        raise ValueError(f"{key} outside synthetic model range [{low}, {high}]")
    return v


def validate(m):
    """Reject unsupported configurations before writing any engine input."""
    ref = default_model()
    _keys(m, ref, "model")
    if m["schema"] != ref["schema"]:
        raise ValueError("Unsupported synthetic model version")
    for k in ("source", "water", "primary"):
        _keys(m[k], ref[k], k)
    s, w, p = m["source"], m["water"], m["primary"]
    sad = _scalar(m, "sad_mm", 700, 1500)
    ssd = _scalar(w, "ssd_mm", 650, 1600)
    radius = _scalar(s, "radius_mm", 0, 5)
    target = _scalar(s, "target_half_width_mm", 10, 200)
    block = _scalar(m, "block_half_width_mm", 30, 250)
    aperture = _scalar(p, "projected_radius_mm", 10, 300)
    outer = _scalar(p, "outer_radius_mm", 15, 250)
    probs = s["bin_probabilities"]
    if not isinstance(probs, list) or not 1 <= len(probs) <= 200:
        raise ValueError("Specify 1 to 200 photon-number bins")
    prob = _numbers(probs, (len(probs),), "probabilities")
    energy = _numbers(s["energy_edges_MeV"], (len(probs) + 1,), "energy")
    if np.any(np.diff(energy) <= 0) or energy[0] < 0.01 or energy[-1] > 20:
        raise ValueError("Energies must increase within 0.01 to 20 MeV")
    if prob.min() < 0 or abs(float(prob.sum()) - 1) > 1e-8:
        raise ValueError("Photon bin probabilities must be nonnegative and sum to one")
    intervals = [p["z_mm"], m["y_jaw_z_mm"], m["x_jaw_z_mm"], m["mlc_z_mm"]]
    z = _numbers(intervals, (4, 2), "component intervals").ravel()
    if np.min(np.diff(np.r_[0, z, min(ssd, sad)])) < 0.1:
        raise ValueError(
            "Require ordered, separated primary, Y jaws, X jaws and MLC before water and SAD"
        )
    if max(aperture, np.sqrt(2) * target) * z[1] / sad + radius >= outer:
        raise ValueError("Primary outer radius too small for aperture or source cone")
    if np.sqrt(2) * target * z[-1] / sad + radius >= block:
        raise ValueError("Source can bypass the lateral edge of a collimator")
    for key in ("nxy", "nz"):
        if type(w[key]) is not int or w[key] < 3 or w[key] > 401:
            raise ValueError(f"Invalid water grid {key}")
    if w["nxy"] % 2 != 1 or w["nxy"] ** 2 * w["nz"] > 3_000_000:
        raise ValueError("Use an odd transverse count and at most 3 million voxels")
    _scalar(w, "pitch_mm", 0.2, 20)
    _scalar(w, "dz_mm", 0.2, 20)
    if not isinstance(m["leaf_edges_mm"], list) or not 2 <= len(m["leaf_edges_mm"]) <= 121:
        raise ValueError("Specify 1 to 120 leaf pairs")
    n = len(m["leaf_edges_mm"]) - 1
    edges = _numbers(m["leaf_edges_mm"], (n + 1,), "leaf edges")
    if np.any(np.diff(edges) < 0.01) or np.max(abs(edges)) > 250:
        raise ValueError("Invalid leaf edges")
    _keys(m["fields"], ref["fields"], "fields")
    for name, field in m["fields"].items():
        _keys(field, ref["fields"]["open"], name)
        _scalar(field, "collimator_deg", -360, 360)
        x1, x2, y1, y2 = _numbers(field["jaws_mm"], (4,), "jaws")
        tips = _numbers(field["tips_mm"], (n, 2), "tips")
        if not x1 < x2 or not edges[0] <= y1 < y2 <= edges[-1]:
            raise ValueError(f"{name} has crossed jaws or lies outside the MLC rows")
        if np.any(tips[:, 0] > tips[:, 1]) or np.max(abs(tips)) > 250:
            raise ValueError(f"{name} has crossed or out-of-range tips")
        # Keep the nominal aperture fully inside both generated and primary cones.
        corner = math.hypot(max(abs(x1), abs(x2)), max(abs(y1), abs(y2)))
        if corner > min(aperture, target) + 1e-9:
            raise ValueError(f"{name} corners extend beyond the primary or source support")
    return m


def load_model(path=None):
    return validate(default_model() if path is None else json.loads(Path(path).read_text()))


def grid_mm(m, *, centered=False):
    w = m["water"]
    x = (np.arange(w["nxy"] + 1) - w["nxy"] / 2) * w["pitch_mm"]
    z = np.arange(w["nz"] + 1) * w["dz_mm"]
    if centered:
        z = z - z[-1] / 2
    return x, x.copy(), z


def rectangles(m, name):
    """Exact nominal jaw-clipped openings at isocentre, local beam axes."""
    field = m["fields"][name]
    xa, xb, ya, yb = field["jaws_mm"]
    edges = m["leaf_edges_mm"]
    for (left, right), lo, hi in zip(field["tips_mm"], edges, edges[1:]):
        x1, x2, y1, y2 = max(xa, left), min(xb, right), max(ya, lo), min(yb, hi)
        if x2 > x1 and y2 > y1:
            yield x1, x2, y1, y2


def aperture(m, name):
    angle = math.radians(m["fields"][name]["collimator_deg"])
    c, s = math.cos(angle), math.sin(angle)
    area = mx = my = 0.0
    for x1, x2, y1, y2 in rectangles(m, name):
        a = (x2 - x1) * (y2 - y1)
        mx += a * (x1 + x2) / 2
        my += a * (y1 + y2) / 2
        area += a
    centroid = [(c * mx - s * my) / area, (s * mx + c * my) / area] if area else None
    return {"area_mm2": area, "centroid_mm": centroid}
