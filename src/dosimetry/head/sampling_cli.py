"""Run, resume and verify a fixed-budget MLC sampling comparison."""

from __future__ import annotations

import csv
import io
from pathlib import Path
from zipfile import BadZipFile

import numpy as np

from .sampling import PATTERN_NAMES, Design
from .sampling_analysis import analyse, geometry_tables
from .sampling_io import collect, start, verify_plan
from .study_io import _equal, load
from .transport import digest, write_json


def register_sampling(sub):
    p = sub.add_parser(
        "mlc-sampling", allow_abbrev=False, help="Compare four fixed-budget MLC sampling rules"
    )
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--pattern", choices=PATTERN_NAMES, help="Default bands")
    p.add_argument("--gap-mm", type=float, help="Single sweep gap in (0,20] mm")
    p.add_argument("--states", type=int, help="Snapshots per competing method (25)")
    p.add_argument(
        "--budget", type=int, help="Total histories per method per repeat (1200000, multiple of 20)"
    )
    p.add_argument("--repeats", type=int, help="Independent schedule and engine repeats (4)")
    p.add_argument(
        "--reference-states", type=int, help="Independent fine stratified reference count (100)"
    )
    p.add_argument(
        "--reference-factor", type=int, help="Reference histories divided by the test budget (4)"
    )
    p.add_argument("--seed", type=int, help="First RANMAR seed and sampling key (9101)")
    p.add_argument("--workers", type=int, default=1, help="EGSnrc processes (1..16)")
    p.add_argument("--run", action="store_true", help="Launch actual EGSnrc transport")
    p.add_argument(
        "--resume",
        action="store_true",
        help="Use saved design and verify previously completed repeats",
    )
    p.add_argument("--no-plots", action="store_true")
    p.set_defaults(func=command)
    p = sub.add_parser(
        "mlc-sampling-check", allow_abbrev=False, help="Verify or replot MLC sampling results"
    )
    p.add_argument("folder", type=Path)
    p.add_argument("--plot", action="store_true", help="Regenerate plots after verification")
    p.set_defaults(func=command)


def _csv(rows):
    buf = io.StringIO()
    w = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return buf.getvalue()


def _summary(folder, plan, tables, water, hashes):
    return {
        "schema": "dosimetry.mlc_sampling_report.v1",
        "clinical_use": False,
        "transport": water is not None,
        "design": plan["design"],
        "plan_sha256": digest(folder / "plan.json"),
        "engine": load(folder / "engine.json") if water is not None else None,
        "results_sha256": hashes,
        "comparison_histories": plan["comparison_histories"],
        "reference_histories": plan["reference_histories"],
        "native_scores": plan["scores"] if water is not None else 0,
        "comparison": tables.get("comparison", []),
        "geometry": tables["geometry"],
    }


def _report(folder, plan, tables, water):
    hashes = {}
    for name, rows in tables.items():
        path = folder / (name + ".csv")
        path.write_bytes(_csv(rows).encode())
        hashes[path.name] = digest(path)
    if water is not None:
        path = folder / "water.npz"
        np.savez_compressed(path, **water)
        hashes[path.name] = digest(path)
    result = _summary(folder, plan, tables, water, hashes)
    write_json(folder / "summary.json", result)


def _verify_outputs(folder, plan, tables, water):
    summary = load(folder / "summary.json")
    hashes = summary["results_sha256"]
    expected = {name + ".csv" for name in tables}
    if water is not None:
        expected.add("water.npz")
    if set(hashes) != expected or any(digest(folder / k) != h for k, h in hashes.items()):
        raise ValueError("Changed result file")
    for name, rows in tables.items():
        # Parse numbers with tolerance for roundoff on different machines.
        with (folder / (name + ".csv")).open(newline="", encoding="utf8") as f:
            reader = csv.DictReader(f)
            if reader.fieldnames != list(rows[0]):
                raise ValueError(f"Changed {name} header")
            saved = list(reader)
        if len(rows) != len(saved):
            raise ValueError(f"Changed {name} row count")
        for a, b in zip(rows, saved):
            for k, v in a.items():
                expected = "" if v is None else v
                _equal(expected, type(expected)(b[k]), name)
    if water is not None:
        with np.load(folder / "water.npz", allow_pickle=False) as f:
            if set(f.files) != set(water) or any(
                not np.allclose(f[k], v, rtol=1e-10, atol=1e-28) for k, v in water.items()
            ):
                raise ValueError("Water slab maps differ")
    _equal(_summary(folder, plan, tables, water, hashes), summary)


def process(folder, plan, *, run=False, check=False, workers=1, plots=True):
    tables = geometry_tables(plan)
    water = None
    if run:
        other, water = analyse(
            plan, collect(folder, plan, None if check else workers), tables["geometry"]
        )
        tables.update(other)
    if check:
        _verify_outputs(folder, plan, tables, water)
        print("Verified", plan["scores"] if run else 0, "native scores and all sampling tables.")
    else:
        _report(folder, plan, tables, water)
    if plots:
        from .sampling_plot import draw

        draw(folder, plan, tables, water)
    for row in tables.get("comparison", []):
        print(
            f"{row['method']:11s}   opening RMS {row['geometry_rms_mu']:.3f} MU   "
            f"delivery RMSE {row['delivery_rmse_pct']:.2f}%   mean difference "
            f"{row['mean_difference_pct']:.2f}%   combined SE {row['combined_se_pct']:.2f}%"
        )
    print("EGSnrc water comparison" if run else "Geometry only. Resume for transport.", folder)
    return tables


def command(a):
    try:
        if a.command == "mlc-sampling-check":
            folder = a.folder.resolve()
            plan = verify_plan(folder)
            return process(
                folder, plan, check=True, run=(folder / "engine.json").is_file(), plots=a.plot
            )
        folder = a.out.resolve()
        base = Design(**load(folder / "plan.json")["design"]) if a.resume else Design()
        options = {
            k: getattr(a, k) if getattr(a, k) is not None else v for k, v in vars(base).items()
        }
        plan = start(folder, Design(**options), run=a.run, resume=a.resume, workers=a.workers)
        return process(folder, plan, run=a.run, workers=a.workers, plots=not a.no_plots)
    except (OSError, ValueError, TypeError, IndexError, KeyError, RuntimeError, BadZipFile) as exc:
        raise SystemExit(f"MLC sampling stopped. {exc}") from exc
