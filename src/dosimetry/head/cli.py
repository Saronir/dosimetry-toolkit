"""CLI for generating and testing a deliberately synthetic static linac."""

from __future__ import annotations

import json
from pathlib import Path

from .analysis import analyze, compare, extract, read_case
from .deck import render
from .model import load_model
from .primary import reference, viewer_files
from .transport import FIELDS, executable, run_all, seeds_for, write_json


def register(sub):
    p = sub.add_parser("head", help="Synthetic linac and EGSnrc water test", allow_abbrev=False)
    p.add_argument("--out", required=True, type=Path, help="New output directory")
    p.add_argument("--case", choices=("suite", *FIELDS), default="suite")
    p.add_argument("--model", type=Path, help="Edited copy of generated model.json")
    p.add_argument("--run", action="store_true", help="Transport photons and secondaries with egs_app")
    p.add_argument(
        "--histories", type=int, default=100000, help="EGSnrc histories per case, multiple of 10"
    )
    p.add_argument("--workers", type=int, default=1, help="Independent fields in parallel (1 to 5)")
    p.add_argument("--seed", type=int, default=1802, help="First RANMAR seed, 1 to 31327")
    p.add_argument("--rays", type=int, default=100000, help="Geometric test sample size, 100 to 1000000")
    p.add_argument(
        "--save-rays", action="store_true", help="Export reusable synthetic photons as primaries.npz"
    )
    p.add_argument(
        "--check-geometry", action="store_true", help="Compare EGS++ region crossings to analytic rays"
    )
    p.add_argument(
        "--compare-to", type=Path, help="Compare --run with a previous run using a different seed"
    )
    p.add_argument("--no-plots", action="store_true")
    p.set_defaults(func=command)
    q = sub.add_parser("head-check", help="Reopen synthetic linac results without EGSnrc")
    q.add_argument("first", type=Path, help="A complete head run directory")
    q.add_argument("--repeat", type=Path, help="Another run to compare")
    q.add_argument("--case", choices=("suite", *FIELDS), default="suite")
    q.set_defaults(func=review)


def review(a):
    try:
        names = FIELDS if a.case == "suite" else (a.case,)
        if a.repeat:
            data = compare(a.first, a.repeat, names)
        else:
            m = load_model(a.first / "model.json")
            data = {}
            for name in names:
                grid, record = read_case(m, a.first, name)
                info, _ = extract(m, grid)
                data[name] = {"histories": record["histories"], **info}
        print(json.dumps(data, indent=2, allow_nan=False))
    except (ValueError, OSError, RuntimeError, KeyError) as exc:
        raise SystemExit(f"Head readback stopped. {exc}") from exc


def command(a):
    try:
        generate(a)
    except (ValueError, OSError, RuntimeError, KeyError) as e:
        raise SystemExit(f"Head test stopped. {e}") from e


def generate(a):
    m = load_model(a.model)
    names = FIELDS if a.case == "suite" else (a.case,)
    if not 100 <= a.rays <= 1_000_000:
        raise ValueError("Use 100 to 1,000,000 geometric rays")
    if not 1 <= a.workers <= 5:
        raise ValueError("Use 1 to 5 workers")
    if a.compare_to:
        if not a.run or m != load_model(a.compare_to / "model.json"):
            raise ValueError("--compare-to requires --run and identical models")
        for name in names:
            _, run = read_case(m, a.compare_to, name)
            if run["ranmar"] == list(seeds_for(name, a.seed)):
                raise ValueError("Choose a different --seed for the second run")
    decks = {name: render(m, name, a.histories, seeds_for(name, a.seed)) for name in names}
    if a.run:
        executable()

    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "model.json", m)
    for name in names:
        folder = out / name
        folder.mkdir()
        (folder / "model.egsinp").write_text(decks[name])
        viewer_files(m, name, folder)
    ref = reference(m, names, out, a.rays, a.seed, a.save_rays)
    write_json(out / "geometric.json", ref)
    for name, record in ref["fields"].items():
        print(
            f"{name:8}  {record['area_mm2'] / 100:6.2f} cm²   "
            f"{record['spot_geometric_fraction']:7.3%} direct rays",
            flush=True,
        )
        if not record["point_inside_6se"]:
            raise RuntimeError(
                f"Unexpected geometric sampling discrepancy for {name}. Inspect geometric.json"
            )
    if not a.no_plots:
        from .draw import model_plot

        model_plot(m, out, names, ref)
    if a.check_geometry:
        from .probe import check_geometry

        geo = check_geometry(m, names, out, a.rays, a.seed)
        write_json(out / "geometry_check.json", geo)
        print(f"EGS++ matched the direct-ray test for {a.rays:,} rays per field.", flush=True)
    if a.run:
        run_all(m, out, names, a.histories, a.seed, a.workers)
        report = analyze(m, out, names, not a.no_plots)
        if "stair_vs_rotated" in report:
            r = report["stair_vs_rotated"]["pearson_after_positive_90_deg"]
            print(f"Stepped versus rotated field after +90° rotation, r = {r}")
        if a.compare_to:
            write_json(out / "replicate.json", compare(a.compare_to, out, names))
        print(f"EGSnrc readback complete. Synthetic results in {out}")
    else:
        print(f"Inputs and geometric checks only in {out}. Add --run with a new output path for dose.")
