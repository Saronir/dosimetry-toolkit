"""Streaming water analysis, optional comparator scans and reproducible exports."""

import csv
from pathlib import Path

import numpy as np

from ..head.transport import digest, write_json
from .reference import names, read_json
from .scans import read_scans
from .water import restore
from .water_field import CENTERS, dimensions, occlusion, radius, screens
from .water_peak import estimate
from .water_run import check_job
from .water_scores import (
    Curve,
    Extract,
    centers,
    current_scores,
    se,
    volume_scores,
    xy_difference,
)

DEPTHS = (15.0, 50.0, 100.0, 150.0, 200.0, 250.0)


def table(path, rows, columns=None):
    with path.open("w", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=columns or list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def comparator(w, beam_file, scans):
    if bool(beam_file) != bool(scans):
        raise ValueError("Provide both --beam and --scans, or neither")
    if beam_file is None:
        return {}, {}
    b = read_json(beam_file)
    names(b, "machine_id beam_id")
    setup = b["setup"]
    field = w.study.beam.field
    x1, x2, y1, y2 = field.jaws_mm
    size = [x2 - x1, y2 - y1]
    if (
        b.get("schema") != "dosimetry.water_photons.v1"
        or b.get("mode") != "flattened"
        or b.get("provenance") not in ("measured", "synthetic")
        or setup.get("medium") != "water"
        or setup.get("ssd_mm") != 1000
        or setup.get("central_axis") is not True
        or setup.get("field_at_surface_mm") != size
    ):
        raise ValueError(
            "Comparator must match the flattened field, 100 cm SSD and central axis in water"
        )
    if b["provenance"] == "measured" and (
        b["machine_id"] == "DEMO" or b["beam_id"] == "6X-test"
    ):
        raise ValueError("The demo identifiers are reserved for synthetic data")
    # A width alone cannot identify an asymmetric or MLC-shaped aperture.
    shaped = (
        x1 != -x2 or y1 != -y2 or any(lo > x1 or hi < x2 for lo, hi in field.tips_mm)
    )
    explicit = "jaws_mm" in setup or "tips_mm" in setup
    if (shaped or explicit) and (
        setup.get("jaws_mm") != list(field.jaws_mm)
        or setup.get("tips_mm") != list(map(list, field.tips_mm))
    ):
        raise ValueError(
            "Comparator needs explicit matching setup.jaws_mm and setup.tips_mm"
        )
    curves = {}
    for (kind, fx, fy, d), points in read_scans(Path(scans), b).items():
        if kind == "output_factor" or [fx, fy] != size:
            continue
        curves[kind, d] = np.array(points).T
    if not curves:
        raise ValueError("No PDDs or profiles for this field in the comparator")
    return {
        **{k: b[k] for k in ("machine_id", "beam_id", "mode", "provenance", "setup")},
        "beam_sha256": digest(beam_file),
        "scans_sha256": digest(scans),
    }, curves


def options(
    w,
    depths=None,
    width=10.0,
    slab=8.0,
    tpr=None,
    dd10x=None,
    beam_file=None,
    scans=None,
):
    r, quality = radius(tpr, dd10x)
    meta, ref = comparator(w, beam_file, scans)
    selected = set(DEPTHS if depths is None else depths)
    selected.update(d for k, d in ref if k != "pdd")
    if (
        not selected
        or len(selected) > 64
        or not all(np.isfinite(d) and 0 < d < 300 for d in selected)
    ):
        raise ValueError("Supply 1 to 64 distinct profile depths inside the water tank")
    if not (w.pitch <= width <= 100 and w.dz <= slab <= 100):
        raise ValueError(
            "Averaging widths must cover at least one voxel and be at most 100 mm"
        )
    if min(selected) < slab / 2 or max(selected) > 300 - slab / 2:
        raise ValueError("A profile slab crosses the tank boundary. Reduce --slab-mm")
    return sorted(selected), r, quality, meta, ref


def _write_grid(folder, w, mean, m2, meta):
    path = folder / "water.3ddose"
    n = w.njobs
    np.sqrt(np.maximum(m2, 0, out=m2) / (n * (n - 1)), out=m2)
    np.divide(m2, mean, where=mean > 0, out=m2)
    m2[mean == 0] = 1.0
    with path.open("w") as f:
        f.write(" ".join(map(str, w.shape[::-1])) + "\n")
        for edges in (w.xy, w.xy, w.depth - 100):
            np.savetxt(f, [edges / 10], fmt="%.10g")
        for values in (mean, m2):
            np.savetxt(f, values.reshape(-1, w.shape[-1]), fmt="%.9g")
    result = {
        "sha256": digest(path),
        "normalization": "dose_to_water_per_phase_space_record",
        "model_id": "IAEA-6X-part-" + w.parts + "-static-research",
    }
    if (
        meta
        and meta["setup"].get("field_at_surface_mm") == [100, 100]
        and meta["setup"].get("depth_mm") == 100
        and not {"tips_mm", "jaws_mm"}.intersection(meta["setup"])
    ):
        result.update(
            {
                k: meta[k]
                for k in ("machine_id", "beam_id", "setup", "mode", "provenance")
            }
        )
        result["schema"] = "dosimetry.static_water.v1"
    else:
        result["schema"] = "dosimetry.water_unbound.v1"
    write_json(folder / "grid.json", result)


def collect(w, out, folder, depths, width, slab, meta, export_grid):
    op = Extract(w, depths, width, slab)
    h = np.zeros((len(CENTERS),) * 2, dtype=np.int64)
    samples = {}
    current = []
    seen = 0
    empty = 0
    if export_grid:
        mean = np.zeros(w.shape)
        m2 = np.zeros_like(mean)
    for i in range(w.njobs):
        with np.load(check_job(w, out, i), allow_pickle=False) as z:
            a = z["dose"]
            side = z["sides"]
            if (
                a.shape != w.shape
                or not np.isfinite(a).all()
                or np.any(a < 0)
                or side.shape != (w.shape[0], 3, 4, 2, 2)
                or not np.isfinite(side).all()
                or np.any(side < 0)
            ):
                raise ValueError("Invalid dose grid or side tallies")
            empty += int(not np.any(a))
            current.append(side)
            h += z["origins"]
            seen += int(z["seen"])
            for key, v in op(a).items():
                samples.setdefault(key, []).append(v)
            if export_grid:
                delta = a - mean
                mean += delta / (i + 1)
                m2 += delta * (a - mean)
                del delta
            del a
    if export_grid:
        _write_grid(folder, w, mean, m2, meta)
    masks = []
    curves = {}
    for key, data in samples.items():
        jobs = np.stack(data)
        if key[0] == "square":
            continue
        if key[0] == "mask":
            masks.append(volume_scores(key[1], jobs))
        elif key[0] == "pdd":
            curves[key] = Curve(
                centers(w.depth),
                jobs,
                int(jobs.mean(0).argmax()),
                peak=estimate(centers(w.depth), jobs, len(w.studies)),
            )
        else:
            curves[key] = Curve(
                centers(w.xy),
                jobs,
                len(w.xy) // 2 - 1,
                square=np.array(samples["square", key[1]]),
            )
    return curves, masks, current_scores(w, np.stack(current)), h, seen, empty


def normalization(curves, d):
    """Off-axis band contrasts, computed within jobs before propagation."""
    x, y = (curves["profile_" + a, d] for a in "xy")
    band = (np.abs(x.axis) >= 10) & (np.abs(x.axis) <= 40)
    row = {
        "depth_mm": d,
        "x_strip_Gy_per_record": x.jobs[:, x.anchor].mean(),
        "y_strip_Gy_per_record": y.jobs[:, y.anchor].mean(),
        "square_Gy_per_record": x.reference.mean(),
    }
    for mode in ("separate", "shared"):
        terms = []
        for c in (x, y):
            num = c.jobs[:, band].mean(1)
            den = c.reference if mode == "shared" else c.jobs[:, c.anchor]
            if min(np.count_nonzero(num), np.count_nonzero(den)) < 2:
                break
            q = 100 * num.mean() / den.mean()
            terms.append((q, (100 * num - q * den) / den.mean()))
        row[mode + "_pp"] = terms[0][0] - terms[1][0] if len(terms) == 2 else None
        row["u_" + mode + "_pp"] = (
            se(terms[0][1] - terms[1][1]) if len(terms) == 2 else None
        )
    return row


def compare(curves, ref):
    rows = []
    summary = []
    for key, (x, y) in ref.items():
        curve = curves[key]
        ok = (x >= curve.axis[0]) & (x <= curve.axis[-1])
        val, err = curve.values(x[ok]) if ok.any() else ([], [])
        k = 0
        delta = []
        for j, (p, q) in enumerate(zip(x, y)):
            v = u = diff = None
            status = "outside_voxel_centers"
            if ok[j]:
                status = "unscored_anchor"
                if np.isfinite(val[k]) and not np.isfinite(err[k]):
                    status = "sparse"
                    v = val[k]
                elif np.isfinite(val[k]):
                    v, u = val[k], err[k]
                    diff = v - q
                    delta.append(diff)
                    status = "compared"
                k += 1
            rows.append(
                {
                    "kind": key[0],
                    "depth_mm": key[1] or p,
                    "position_mm": p if key[1] else 0.0,
                    "reference_pct": q,
                    "mc_pct": v,
                    "u_mc_pp": u,
                    "delta_pp": diff,
                    "status": status,
                }
            )
        summary.append(
            {
                "kind": key[0],
                "depth_mm": key[1] or None,
                "compared": len(delta),
                "skipped": len(x) - len(delta),
                "rmse_pp": np.sqrt(np.mean(np.square(delta))) if delta else None,
                "max_abs_delta_pp": np.max(np.abs(delta)) if delta else None,
            }
        )
    return rows, summary


def analyze(
    out,
    *,
    report=None,
    depths=None,
    width=10.0,
    slab=8.0,
    tpr=None,
    dd10x=None,
    beam_file=None,
    scans=None,
    export_grid=False,
):
    from .water_plot import plots

    w = restore(out)
    s = w.study
    depths, r, quality, meta, ref = options(
        w, depths, width, slab, tpr, dd10x, beam_file, scans
    )
    folder = report or out / ("comparison" if ref else "report")
    folder.mkdir(parents=True, exist_ok=True)
    curves, masks, current, h, seen, empty = collect(
        w, out, folder, depths, width, slab, meta, export_grid
    )
    warnings = [
        "Approximate 1 SE across disjoint slices. No incident primary IDs, upstream latent variance or head uncertainty.",
        "Profiles share one central square per depth. Zero deposits do not establish zero uncertainty.",
        "Side currents and geometric clearance cannot establish LCPE. Source visibility is a proxy without primary labels.",
    ]
    if empty:
        warnings.append(
            f"{empty} of {w.njobs} jobs have no water deposits. Retained all records. Check field and statistics."
        )
    if not ref:
        warnings.append(
            "No reference scans supplied. No agreement with measurements has been established."
        )
    elif meta["provenance"] == "synthetic":
        warnings.append("Synthetic comparator. No measured beam validation.")
    if w.njobs < 5:
        warnings.append("Few repeats. Interpret standard errors cautiously.")
    pdd = curves["pdd", 0]
    peak = pdd.axis[pdd.anchor]
    peak_info = pdd.peak.summary if pdd.peak is not None else None
    if peak_info is None:
        warnings.append(
            "Insufficient buildup data for a peak fit. Using the sampled maximum with conditional SE."
        )
    elif (
        peak_info["boundary_fraction"] > 0.05
        or peak_info["dmax_mm"] in peak_info["search_mm"]
    ):
        warnings.append(
            "Peak estimates reach the search boundary. The fitted dmax is poorly constrained."
        )
    if pdd.jobs.any() and not 5 <= peak <= 45:
        warnings.append(
            "The sampled maximum lies outside the fitted buildup window. Inspect raw dose before interpreting dmax."
        )
    if not np.any(pdd.jobs):
        warnings.append("Empty PDD region. Increase sampling or inspect the aperture.")
    elif se(pdd.jobs[:, pdd.anchor]) > 0.05 * pdd.jobs[:, pdd.anchor].mean():
        warnings.append(
            "The sampled peak has over 5% relative SE. Inspect the raw and fitted peak estimates."
        )
    if s.cube_mm < max(w.pitch, w.dz):
        warnings.append(
            "Reference cube is smaller than a voxel along at least one axis."
        )
    shape_rows = []
    screen_rows = []
    profiles = []
    for d in depths:
        dims = {}
        for ax in "xy":
            key = ("profile_" + ax, d)
            c = curves[key]
            profiles.extend(c.rows(key))
            pct, _err = c.values()
            shape = dimensions(c.axis, pct)
            a = c.reference
            noisy = (
                not a.mean()
                or se(a) > 0.1 * a.mean()
                or np.count_nonzero(a) < len(a) / 2
            )
            if not noisy:
                dims[ax] = shape
            ref_shape = dimensions(*ref[key]) if key in ref else {}
            for metric in ("fwhm_mm", "left_80_20_mm", "right_80_20_mm"):
                q = ref_shape.get(metric)
                shape["reference_" + metric] = q
                usable = not noisy and all(
                    t.get("left_crossings") == t.get("right_crossings") == 1
                    for t in (shape, ref_shape)
                )
                shape["delta_" + metric] = (
                    shape[metric] - q
                    if usable and q is not None and shape[metric] is not None
                    else None
                )
            shape_rows.append(
                dict(depth_mm=d, axis=ax, cax_sparse_or_noisy=bool(noisy), **shape)
            )
        screen_rows += screens(s.beam.field, d, dims, r, s.cube_mm, width)
    if any(t["screen"] == "indeterminate" for t in screen_rows):
        warnings.append(
            "Some profile clearances are unresolved. Inspect CAX precision and multiple or missing 50% crossings."
        )
    if any(a["screen"].endswith("risk") for a in screen_rows):
        warnings.append(
            "At least one region has less lateral margin than the selected rLCPE. See lcpe.csv."
        )
    if any(
        min(t["nonzero_cube_jobs"], t["nonzero_mask_jobs"]) < w.njobs for t in masks
    ):
        warnings.append(
            "Some virtual detectors have empty slices. Increase statistics before interpreting the ratios."
        )
    if any(
        t["diagnostic"] == "sparse"
        for t in current
        if t["faces"] == "all" and t["width_mm"] == 5 * w.pitch
    ):
        warnings.append(
            "Sparse lateral-current bins exist even for the widest column. See currents.csv."
        )
    occl, src = occlusion(s.beam.field, h, seen, depths, centers(w.xy))
    if any(row["classification"] != "fully_visible_in_sample" for row in src["cax"]):
        warnings.append(
            "Apparent CAX source is partly or fully blocked, or undersampled. Check occlusion.csv."
        )
    comparison, agreement = compare(curves, ref)
    if any(entry["skipped"] for entry in agreement):
        warnings.append(
            "Some reference points were skipped. See status in comparison.csv."
        )
    paired = [
        {
            "depth_mm": d,
            "position_mm": pos,
            "x_minus_y_pp": delta if np.isfinite(delta) else None,
            "u_x_minus_y_pp": err if np.isfinite(err) else None,
        }
        for d in depths
        for pos, delta, err in zip(*xy_difference(curves, d))
    ]
    table(folder / "xy_difference.csv", paired)
    raw = Curve(pdd.axis, pdd.jobs, pdd.anchor)
    table(folder / "pdd_sampled.csv", list(raw.rows(("pdd", 0))))
    sensitivity = [normalization(curves, d) for d in depths]
    table(folder / "normalization.csv", sensitivity)
    table(folder / "pdd.csv", list(pdd.rows(("pdd", 0))))
    for name, data in (
        ("profiles", profiles),
        ("field_metrics", shape_rows),
        ("lcpe", screen_rows),
        ("currents", current),
        ("occlusion", occl),
        ("volume_averaging", masks),
    ):
        table(folder / (name + ".csv"), data)
    table(
        folder / "comparison.csv",
        comparison,
        [
            "kind",
            "depth_mm",
            "position_mm",
            "reference_pct",
            "mc_pct",
            "u_mc_pp",
            "delta_pp",
            "status",
        ],
    )
    q, u = pdd.values([100.0])
    if not np.isfinite(u[0]):
        warnings.append("Insufficient contributing jobs for PDD at 100 mm.")
    suite_file = out.parent / "benchmark.json"
    generated = False
    if out.name in ("analogue", "combined", "xcse", "split") and suite_file.exists():
        suite = read_json(suite_file)
        generated = (
            bool(suite.get("generated_fixture"))
            and suite.get("schema") == "dosimetry.water_benchmark.v1"
        )
    result = {
        "schema": "dosimetry.water_result.iaea.v1",
        "generated_fixture": generated,
        "research_only": True,
        "study": w.metadata(),
        "engine_sha256": digest(out / "engine.json"),
        "records": s.histories * w.njobs,
        "empty_water_jobs": empty,
        "depths_mm": depths,
        "profile_slab_mm": slab,
        "strip_and_pdd_width_mm": width,
        "dose_unit": "Gy per input phase-space record",
        "normalization_contrasts": sensitivity,
        "profile_normalization": "shared central square",
        "pdd_normalization": "fitted peak" if peak_info else "sampled maximum",
        "peak_fit": peak_info,
        "sampled_dmax_mm": peak if pdd.jobs.any() else None,
        "pdd_100_pct": float(q[0]) if np.isfinite(u[0]) else None,
        "u_pdd_100_pp": float(u[0]) if np.isfinite(u[0]) else None,
        "r_lcpe_mm": r,
        "quality": quality,
        "clearance": screen_rows,
        "occlusion": src,
        "lateral_current_bins": [
            {k: int(v) if isinstance(v, np.integer) else v for k, v in row.items()}
            for row in current
            if row["faces"] == "all" and row["z_start_mm"] <= 100 < row["z_end_mm"]
        ],
        "volume_averaging": masks,
        "comparator": meta or None,
        "agreement": agreement,
        "grid_exported": export_grid,
        "field_metrics": shape_rows,
        "warnings": warnings,
    }
    plots(folder, w, result, curves, comparison, ref, current, occl, h)
    write_json(folder / "summary.json", result)
    return result
