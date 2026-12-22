"""Independent geometric reference for testing source sampling and shadow boundaries."""

from __future__ import annotations

import csv
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from .deck import nums
from .model import aperture


def sample_photons(m, n, seed):
    """Uniform circular spot, uniform target area, histogram energies and solid-angle weights."""
    rng = np.random.default_rng(seed)
    s = m["source"]
    r = s["radius_mm"] * np.sqrt(rng.random(n))
    angle = 2 * np.pi * rng.random(n)
    xy = np.column_stack([r * np.cos(angle), r * np.sin(angle)])
    start = np.column_stack([xy, np.full(n, -m["water"]["ssd_mm"], dtype=float)])
    a = s["target_half_width_mm"]
    target = rng.uniform(-a, a, size=(n, 2))
    delta = np.column_stack([target - xy, np.full(n, m["sad_mm"], dtype=float)])
    d2 = np.einsum("ij,ij->i", delta, delta)
    unit = delta / np.sqrt(d2)[:, None]
    edges = np.asarray(s["energy_edges_MeV"])
    prob = np.asarray(s["bin_probabilities"])
    bins = rng.choice(len(prob), n, p=prob / prob.sum())
    energy = rng.uniform(edges[bins], edges[bins + 1])
    return dict(
        origin_mm=start,
        direction=unit,
        energy_MeV=energy,
        target_xy_mm=target,
        weight_sr=(2 * a) ** 2 * unit[:, 2] / d2,
    )


def line_of_sight(m, name, original_xy, target_xy):
    """Intersect each straight line with the full thickness of each focused opening.

    At a distance d, diversion from the nominal isocentre target in projected
    coordinates equals (SAD/d - 1) times the off-axis source position. Thus
    both faces suffice for a convex hole. For a stepped MLC, check each
    traversed y-row separately to catch rays clipping an interior tip.
    """
    f = m["fields"][name]
    a = math.radians(f["collimator_deg"])
    local = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
    s = np.asarray(original_xy) @ local
    t = np.asarray(target_xy) @ local

    def project(d):
        return t + (m["sad_mm"] / d - 1.0) * s

    keep = np.ones(len(t), dtype=bool)
    for d in m["primary"]["z_mm"]:
        p = project(d)
        keep &= np.sum(p * p, axis=1) < m["primary"]["projected_radius_mm"] ** 2
    for j, jaw in enumerate(("x_jaw_z_mm", "y_jaw_z_mm")):
        lo, hi = f["jaws_mm"][2 * j : 2 * j + 2]
        for d in m[jaw]:
            xy = project(d)[:, j]
            keep &= (xy >= lo) & (xy < hi)

    take = np.flatnonzero(keep)
    x0, y0 = project(m["mlc_z_mm"][0])[take].T
    x1, y1 = project(m["mlc_z_mm"][1])[take].T
    lower, upper = np.minimum(y0, y1), np.maximum(y0, y1)
    edges = m["leaf_edges_mm"]
    ok = (lower >= edges[0]) & (upper < edges[-1])
    for (a, b), lo, hi in zip(f["tips_mm"], edges, edges[1:]):
        idx = np.flatnonzero(ok & (lower < hi) & (upper >= lo))
        if not len(idx):
            continue
        if b <= a:
            ok[idx] = False
            continue
        dy = y1[idx] - y0[idx]
        dx = x1[idx] - x0[idx]
        v = dy != 0
        with np.errstate(over="ignore"):
            p = np.divide(lo - y0[idx], dy, out=np.zeros_like(dy), where=v).clip(0, 1)
            q = np.divide(hi - y0[idx], dy, out=np.ones_like(dy), where=v).clip(0, 1)
        u, w = x0[idx] + p * dx, x0[idx] + q * dx
        ok[idx] = (np.minimum(u, w) >= a) & (np.maximum(u, w) < b)
    keep[take] = ok
    return keep


def reference(m, names, out, n, seed, save_rays):
    packet = sample_photons(m, n, seed)
    target = packet["target_xy_mm"]
    start = packet["origin_mm"][:, :2]
    weight = packet["weight_sr"]
    s = m["source"]
    data = {
        "histories": n,
        "generator": "NumPy default_rng",
        "seed": seed,
        "mean_energy_MeV": float(packet["energy_MeV"].mean()),
        "analytic_mean_energy_MeV": float(
            np.dot(s["bin_probabilities"], np.convolve(s["energy_edges_MeV"], [0.5, 0.5], "valid"))
        ),
        "fields": {},
    }
    for name in names:
        visible = line_of_sight(m, name, start, target)
        centered = line_of_sight(m, name, np.zeros_like(start), target)
        info = aperture(m, name)
        expected = info["area_mm2"] / (2 * s["target_half_width_mm"]) ** 2
        p = float(centered.mean())
        se = math.sqrt(expected * (1 - expected) / n)
        info.update(
            expected_point_fraction=expected,
            sample_point_fraction=p,
            point_standard_error=se,
            point_inside_6se=abs(p - expected) <= 6 * se + 1 / n,
            spot_geometric_fraction=float(visible.mean()),
            spot_weighted_fraction=float(weight[visible].sum() / weight.sum()),
        )
        data["fields"][name] = info
        if save_rays:
            packet["clear_" + name] = visible
    if save_rays:
        np.savez_compressed(Path(out) / "primaries.npz", **packet)
    return data


def viewer_files(m, name, folder):
    """Two static snapshots for the existing generic beam's-eye viewer."""
    f = m["fields"][name]
    y0, x1 = m["y_jaw_z_mm"][0], m["x_jaw_z_mm"][1]
    z0, z1 = m["mlc_z_mm"]
    attrs = dict(
        sad=m["sad_mm"],
        jaw_distance=(y0 + x1) / 2,
        jaw_thickness=x1 - y0,
        mlc_distance=(z0 + z1) / 2,
        leaf_thickness=z1 - z0,
        leaf_travel=250,
        jaw_travel=250,
    )
    root = ET.Element("machine", {k: str(v) for k, v in attrs.items()})
    ET.SubElement(root, "leaves", edges=nums(m["leaf_edges_mm"]))
    ET.ElementTree(root).write(folder / "machine.xml", encoding="utf-8", xml_declaration=True)
    tips = np.asarray(f["tips_mm"]).T.ravel()
    header = "time_s,mu,gantry_deg,collimator_deg,couch_deg,x1_mm,x2_mm,y1_mm,y2_mm,beam_on".split(",")
    header += [f"{b}{i}" for b in "ab" for i in range(len(f["tips_mm"]))]
    with (folder / "delivery.csv").open("w", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(header)
        for i in (0, 1):
            w.writerow([i, i, 0, f["collimator_deg"], 0, *f["jaws_mm"], 1 - i, *tips])
