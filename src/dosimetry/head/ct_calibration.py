"""Measure spherical insert ROIs in a reference CT using physical voxel centres."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .ct import Calibration, numbers
from .ct_dicom import _pixels, _stack
from .transport import write_json


def measure(directory, reference):
    if (
        set(reference) != {"schema", "purpose", "inserts", "media", "min_density_g_cm3"}
        or reference["schema"] != "dosimetry.ct_inserts.v1"
    ):
        raise ValueError("Expected reference insert geometry, known densities and material bands")
    inserts = reference["inserts"]
    if not isinstance(inserts, list) or len(inserts) < 2:
        raise ValueError("Provide two or more reference inserts")
    records, dz = _stack(directory)
    common, _, origin, _, _ = records[0][2]
    _, rows, cols, (dr, dc), axes = common
    col, row = np.array(axes).reshape(2, 3)
    ref = []
    for insert in inserts:
        if set(insert) != {"centre_lps_mm", "radius_mm", "mass_density_g_cm3"}:
            raise ValueError("Invalid reference insert")
        centre = numbers(insert["centre_lps_mm"], 3, "reference centre")
        radius, rho = numbers(
            [insert["radius_mm"], insert["mass_density_g_cm3"]], 2, "radius and mass density"
        )
        if min(radius, rho) <= 0:
            raise ValueError("Radius and mass density must be positive")
        for prev, rad, _, _ in ref:
            if np.linalg.norm(centre - prev) < rad + radius:
                raise ValueError("Reference insert ROIs overlap")
        delta = centre - origin
        for distance, step, count in (
            (col @ delta, dc, cols),
            (row @ delta, dr, rows),
            (delta[2], dz, len(records)),
        ):
            if distance - radius < -step / 2 or distance + radius > (count - 0.5) * step:
                raise ValueError("Reference ROI extends outside CT")
        ref.append((centre, radius, rho, []))
    for z, path, header in records:
        plane = None
        for centre, radius, rho, samples in ref:
            remainder = radius**2 - (z - centre[2]) ** 2
            if remainder < 0:
                continue
            if plane is None:
                plane = _pixels(path, header)
            hu, padding = plane
            delta = centre - header[2]
            dcol = (np.arange(cols) * dc - col @ delta) ** 2
            drow = (np.arange(rows) * dr - row @ delta) ** 2
            select = drow[:, None] + dcol[None, :] <= remainder
            if np.any(padding[select]):
                raise ValueError("Reference ROI intersects pixel padding")
            samples.append(hu[select])
    rows = []
    for i, (_, _, rho, samples) in enumerate(ref):
        if not samples or sum(a.size for a in samples) < 2:
            raise ValueError("Too few pixel centres in a reference ROI")
        a = np.concatenate(samples)
        rows.append(
            dict(
                insert=i + 1,
                mass_density_g_cm3=float(rho),
                n=int(a.size),
                mean_hu=float(a.mean()),
                sd_hu=float(a.std(ddof=1)),
                min_hu=float(a.min()),
                max_hu=float(a.max()),
            )
        )
    rows.sort(key=lambda r: r["mass_density_g_cm3"])
    densities = [r["mass_density_g_cm3"] for r in rows]
    if np.any(np.diff(densities) <= 0):
        raise ValueError("Each insert must have a distinct known density")
    config = dict(
        schema="dosimetry.ct_mass_density.v1",
        purpose=reference["purpose"],
        hu=[r["mean_hu"] for r in rows],
        mass_density_g_cm3=densities,
        media=reference["media"],
        min_density_g_cm3=reference["min_density_g_cm3"],
    )
    return Calibration(config), rows


def fit(directory, reference, out):
    cal, rows = measure(directory, reference)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "calibration.json", cal.config)
    with (out / "measurements.csv").open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return cal
