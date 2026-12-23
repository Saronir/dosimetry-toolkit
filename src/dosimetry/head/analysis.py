"""Dose readback and optional replicate comparison for synthetic head tests."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from ..statistics import summary
from .deck import render
from .model import load_model
from .transport import check_log, checked_grid, digest, write_json


def read_case(m, out, name, *, folder=None, gantry=None, phantom=None):
    folder = Path(out) / name if folder is None else Path(folder)
    run = json.loads((folder / "run.json").read_text())
    deck = folder / "model.egsinp"
    dose = folder / ("synthetic_" + name + ".3ddose")
    if (
        run["field"] != name
        or run["dose_file"] != dose.name
        or run["dose_sha256"] != digest(dose)
        or run["deck_sha256"] != digest(deck)
        or run.get("phantom_sha256") != (phantom["egsphant_sha256"] if phantom else None)
        or render(m, name, run["histories"], run["ranmar"], gantry=gantry, phantom=phantom)
        != deck.read_text()
    ):
        raise ValueError(f"{name} input or score differs from the original run")
    check_log(
        (folder / "engine.log").read_text(errors="replace"),
        name,
        run["histories"],
        run["ranmar"],
        m["sad_mm"],
        phantom=phantom,
    )
    return checked_grid(m, dose, centered=gantry is not None), run


def _correlation(a, b):
    if a.std() == 0 or b.std() == 0:
        return None
    return float(np.corrcoef(a.ravel(), b.ravel())[0, 1])


def extract(m, grid):
    x, y, z = [10 * a for a in grid.centers]
    # A 20-50 mm slab on the default grid. Use available tissue for shallow fixtures.
    mask = (z >= 20) & (z < 50)
    if not mask.any():
        mask[:] = True
    lo, hi = np.flatnonzero(mask)[[0, -1]]
    plane = grid.dose[mask].mean(0)
    total = float(plane.sum())
    center = np.abs(x) <= 10 + 1e-7
    cax = grid.dose[:, center, :][:, :, center]
    cerr = grid.rel_unc[:, center, :][:, :, center]
    depth = cax.mean(axis=(1, 2))
    upper = (cax * cerr).mean(axis=(1, 2))
    field = m["water"]
    centroid = (
        [float((plane * x).sum() / total), float((plane * y[:, None]).sum() / total)]
        if total
        else None
    )
    info = dict(
        slab_mm=[float(10 * grid.z[lo]), float(10 * grid.z[hi + 1])],
        centroid_mm=centroid,
        slab_sum=total,
        central_width_mm=int(center.sum()) * field["pitch_mm"],
        central_mean_in_slab=float(depth[mask].mean()),
        central_peak_bin_mm=float(z[depth.argmax()]) if depth.max() > 0 else None,
        central_mean_slab_perfect_correlation_error=float(upper[mask].mean()),
        high_voxel_uncertainty=summary(grid),
    )
    return info, dict(
        plane=plane, x=x, y=y, z=z, depth=depth, upper=upper, profile=plane[center].mean(0)
    )


def analyze(m, out, names, plots=True):
    rows, curves, runs = {}, {}, {}
    for name in names:
        g, runs[name] = read_case(m, out, name)
        rows[name], curves[name] = extract(m, g)
    report = {
        "source": "egs_app egs_dose_scoring",
        "clinical_use": False,
        "units": "native EGSnrc dose per source fluence, no MU calibration",
        "fields": rows,
    }
    ref = rows.get("open", {}).get("central_mean_in_slab", 0)
    if ref > 0:
        report["normalization"] = "open central mean in slab"
    else:
        ref = max(float(c["plane"].max()) for c in curves.values())
        report["normalization"] = "maximum slab pixel across selected fields"
    if ref <= 0:
        raise ValueError("Empty scoring slab. Increase histories or adjust the phantom.")
    report["reference"] = ref
    for name, c in curves.items():
        rows[name]["relative_central_mean"] = rows[name]["central_mean_in_slab"] / ref
        np.savetxt(
            out / name / "depth.csv",
            np.column_stack([c["z"], c["depth"], c["upper"], c["depth"] / ref]),
            delimiter=",",
            comments="",
            header="z_mm,central_mean,perfect_correlation_error,relative_mean",
        )
        np.savetxt(
            out / name / "profile.csv",
            np.column_stack([c["x"], c["profile"], c["profile"] / ref]),
            delimiter=",",
            comments="",
            header="x_mm,slab_strip_mean,relative_mean",
        )
    if "stair" in rows and "rotated" in rows:
        # Images here have row zero at negative y. Physical CCW maps to k=-1.
        a, b = curves["stair"]["plane"], curves["rotated"]["plane"]
        report["stair_vs_rotated"] = {
            "pearson_same_orientation": _correlation(a, b),
            "pearson_after_positive_90_deg": _correlation(np.rot90(a, -1), b),
            "pearson_after_negative_90_deg": _correlation(np.rot90(a, 1), b),
        }
    if "open" in rows and "closed" in rows and rows["open"]["central_mean_in_slab"] > 0:
        report["closed_over_open_central_slab"] = rows["closed"]["relative_central_mean"]
    write_json(out / "water.json", report)
    if plots:
        from .draw import water_plot

        water_plot(m, out, report, curves, runs)
    return report


def compare(first, second, names):
    """Paired differences between independently seeded *runs*. No region-independence assumption."""
    first, second = Path(first), Path(second)
    m = load_model(first / "model.json")
    if m != load_model(second / "model.json"):
        raise ValueError("Models differ")
    engines = [json.loads((p / "engine.json").read_text()) for p in (first, second)]
    for key in ("engine", "executable_sha256", "pegs_sha256"):
        if engines[0][key] != engines[1][key]:
            raise ValueError(f"Engine metadata differs at {key}")
    report = {
        "mask": "positive in both and pair mean >= 50% of that field's maximum pair mean",
        "notes": "Descriptive only. Selection and voxel correlations prevent a formal fit test.",
        "fields": {},
    }
    for name in names:
        a, run_a = read_case(m, first, name)
        b, run_b = read_case(m, second, name)
        if run_a["ranmar"] == run_b["ranmar"]:
            raise ValueError(f"Repeated RANMAR seed pair for {name}")
        avg = (a.dose + b.dose) / 2
        sd = np.hypot(a.dose * a.rel_unc, b.dose * b.rel_unc)
        use = (avg >= 0.5 * avg.max()) & (sd > 0) & (a.dose > 0) & (b.dose > 0)
        z = (a.dose[use] - b.dose[use]) / sd[use]
        vals = [extract(m, g)[0]["central_mean_in_slab"] for g in (a, b)]
        row = dict(
            histories=[run_a["histories"], run_b["histories"]],
            ranmar=[run_a["ranmar"], run_b["ranmar"]],
            central_slab_means=vals,
            n=int(use.sum()),
            standardized_rms=float(np.sqrt(np.mean(z * z))) if z.size else None,
            standardized_mean=float(z.mean()) if z.size else None,
            fraction_within_2=float((abs(z) <= 2).mean()) if z.size else None,
        )
        if sum(vals):
            row["central_slab_fractional_change"] = 2 * (vals[1] - vals[0]) / sum(vals)
        report["fields"][name] = row
    return report
