"""Run or replay an MLC study. A completed repeat is the restart boundary."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .motion import exposure, trajectory
from .motion_mc import finish, prepare, reopen, run_series, verify_score
from .study import Design
from .study_analysis import analyse, geometry_scan, observe
from .transport import digest, executable, write_json


def load(path):
    return json.loads(path.read_text())


def engine_id():
    app, pegs = executable()
    return dict(engine="egs_app", executable_sha256=digest(app), pegs_sha256=digest(pegs))


def _check_preview(folder, meta):
    d = trajectory(meta["pattern"])
    xy = np.arange(-59.75, 60, 0.5)
    exact = exposure(d, xy, xy)
    sampled = exposure(d, xy, xy, meta["jobs"])
    with np.load(folder / "fluence.npz", allow_pickle=False) as f:
        for key, expected in (("xy_mm", xy), ("exact_mu", exact), ("midpoint_mu", sampled)):
            if not np.array_equal(f[key], expected):
                raise ValueError(f"{folder.name} preview changed at {key}")
    err = sampled - exact
    metrics = dict(
        exact_area_mu_mm2=float(exact.sum() * 0.25),
        max_abs_error_mu=float(abs(err).max()),
        rms_error_mu=float(np.sqrt(np.mean(err**2))),
        blocked_motion_intervals=int(np.count_nonzero(np.diff(d.mu) == 0)),
    )
    _equal(metrics, load(folder / "geometry.json"), folder.name)


def _read_repeat(path, c, engine, grid=None):
    meta = load(path / "schedule.json")
    if (meta["pattern"], meta["steps"], meta["seed"], meta["histories_per_step"]) != (
        c.pattern,
        c.steps,
        c.seed,
        c.histories,
    ):
        raise ValueError(f"Schedule does not match study for {c.tag}")
    if {s.name for s in path.glob("step_*")} != {f"step_{j:03d}" for j in range(c.states)}:
        raise ValueError(f"Missing or unexpected step directory in {c.tag}")
    if engine != load(path / "engine.json"):
        raise ValueError(f"Engine or PEGS changed in {c.tag}")
    if grid is None:
        grid = reopen(path)
        verify_score(path / "combined.3ddose", grid)
    score = load(path / "score.json")
    if (
        score["combined_sha256"] != digest(path / "combined.3ddose")
        or score["max_per_fluence"] != float(grid.dose.max())
        or score["clinical_use"] is not False
    ):
        raise ValueError(f"Combined score metadata mismatch for {c.tag}")
    _check_preview(path, meta)
    return observe(c.pattern, grid)


def _collect(folder, design, workers=None):
    root = folder / "runs"
    engine = load(folder / "engine.json")
    cases = design.cases()
    found = {p.name for p in root.iterdir() if p.is_dir() and not p.name.startswith(".")}
    if found - {c.tag for c in cases}:
        raise ValueError("Unexpected repeat directory in runs/")
    observations = {}
    for k, c in enumerate(cases, 1):
        path = root / c.tag
        label = f"[{k:02}/{len(cases)}] {c.tag}"
        if path.exists():
            print(label, "verifying", flush=True)
            obs = _read_repeat(path, c, engine)
        else:
            if workers is None:
                raise ValueError(f"Missing simulation {c.tag}")
            print(label, f"running {c.states} states × {c.histories:,} histories", flush=True)
            # Never publish a partial repeat as a completed checkpoint.
            with TemporaryDirectory(dir=root, prefix=".building-") as tmp:
                staged = Path(tmp) / c.tag
                d, jobs = prepare(staged, c.pattern, c.steps, c.seed, c.histories)
                try:
                    run_series(staged, d, jobs, workers)
                    obs = _read_repeat(staged, c, engine, finish(staged))
                except Exception:
                    # Keep diagnostics outside runs/ for reproducible failure reports.
                    failed = folder / "failed"
                    failed.mkdir(exist_ok=True)
                    staged.rename(failed / Path(tmp).name.replace(".building-", c.tag + "-"))
                    raise
                staged.rename(path)
        observations[c.tag] = obs
    return analyse(design, observations)


def _equal(expected, saved, key="study"):
    """Accept float formatting noise across machines, but compare all fields."""
    if isinstance(expected, dict):
        if isinstance(saved, dict) and saved.keys() == expected.keys():
            for name, value in expected.items():
                _equal(value, saved[name], f"{key}.{name}")
            return
    elif isinstance(expected, list):
        if isinstance(saved, list) and len(saved) == len(expected):
            for i, (a, b) in enumerate(zip(expected, saved)):
                _equal(a, b, f"{key}[{i}]")
            return
    elif isinstance(expected, float):
        if type(saved) in (int, float) and math.isclose(expected, saved, rel_tol=1e-10, abs_tol=1e-28):
            return
    elif type(saved) == type(expected) and saved == expected:
        return
    raise ValueError(f"Recomputed result differs at {key}")


def _tables(folder, design, transport, workers=None):
    geometry = [r for pattern in design.patterns() for r in geometry_scan(pattern)]
    tables = {"geometry": geometry}
    if transport:
        tables.update(_collect(folder, design, workers))
    return tables


def _report(folder, design, tables):
    hashes = {}
    for name, rows in tables.items():
        if not rows:
            continue
        path = folder / (name + ".csv")
        with path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        hashes[name] = digest(path)
    native = "history" in tables
    data = dict(
        schema="dosimetry.mlc_report.v1",
        clinical_use=False,
        transport=native,
        manifest_sha256=digest(folder / "study.json"),
        csv_sha256=hashes,
        **tables,
    )
    if native:
        data["engine"] = load(folder / "engine.json")
    write_json(folder / "summary.json", data)


def execute(folder, design, *, run=False, resume=False, workers=1, plots=True):
    if type(workers) is not int or not 1 <= workers <= 16:
        raise ValueError("Set workers to 1..16")
    manifest = design.manifest()
    print(
        f"{len(manifest['cases'])} deliveries   {manifest['scores']:,} native scores   "
        f"{manifest['histories']:,} histories planned",
        flush=True,
    )
    if resume:
        if not run:
            raise ValueError("Use --resume with --run")
        old = Design.from_manifest(load(folder / "study.json"))
        if old != design:
            raise ValueError("Study design changed. Choose another output directory.")
    if not resume and folder.exists():
        raise ValueError("Output exists. Use a fresh directory or --resume --run for this study.")
    if run:
        engine = engine_id()
    if not resume:
        folder.mkdir(exist_ok=False, parents=True)
        write_json(folder / "study.json", manifest)
    if run:
        saved = folder / "engine.json"
        if saved.exists() and load(saved) != engine:
            raise ValueError("Refusing to combine different engine or PEGS versions")
        if not saved.exists():
            write_json(saved, engine)
        (folder / "runs").mkdir(exist_ok=True)
    tables = _tables(folder, design, run, workers)
    _report(folder, design, tables)
    if plots:
        from .study_plot import draw

        draw(folder, design, tables)
    if run:
        for row in tables["slopes"]:
            if row["slope"] is not None:
                print(
                    f"{row['pattern']}   log noise vs log histories slope {row['slope']:.3f}   (ideal -0.500)"
                )
        for row in tables["temporal"]:
            print(
                f"{row['pattern']}   {row['states']} vs {row['reference_states']} steps   "
                f"RMS profile difference {row['difference_pct']:.2f}%   estimated noise {row['noise_pct']:.2f}%"
            )
    label = "Study complete" if run else "Geometry only. Use --resume --run for transport."
    print(label, folder)
    return tables


def verify(folder):
    design = Design.from_manifest(load(folder / "study.json"))
    saved = load(folder / "summary.json")
    native = (folder / "engine.json").is_file()
    if (
        saved["schema"] != "dosimetry.mlc_report.v1"
        or saved["clinical_use"] is not False
        or saved["manifest_sha256"] != digest(folder / "study.json")
        or saved["transport"] is not native
    ):
        raise ValueError("Mismatched or unfinished study")
    if native and saved["engine"] != load(folder / "engine.json"):
        raise ValueError("Engine record changed")
    tables = _tables(folder, design, native)
    hashes = {}
    for name, rows in tables.items():
        _equal(rows, saved[name], name)
        if rows:
            path = folder / (name + ".csv")
            hashes[name] = digest(path)
            with path.open(newline="", encoding="utf-8") as f:
                reader = csv.DictReader(f)
                if reader.fieldnames != list(rows[0]):
                    raise ValueError(f"Changed header in {name}.csv")
                data = list(reader)
            if len(data) != len(rows):
                raise ValueError(f"Changed row count in {name}.csv")
            for a, b in zip(rows, data):
                for k, v in a.items():
                    expected = "" if v is None else v
                    _equal(expected, float(b[k]) if isinstance(v, float) else type(expected)(b[k]), name)
    if hashes != saved["csv_sha256"]:
        raise ValueError("A study CSV changed")
    if native:
        manifest = design.manifest()
        print(
            f"Verified {manifest['scores']:,} native scores, {manifest['histories']:,} histories and all study tables."
        )
    else:
        print("Verified analytic geometry and preview tables. No water transport.")
    return tables
