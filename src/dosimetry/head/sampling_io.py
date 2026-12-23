"""Stage and verify independent EGSnrc realizations for MLC sampling tests."""

from __future__ import annotations

from pathlib import Path
from tempfile import TemporaryDirectory

from .analysis import read_case
from .deck import render
from .motion import field_model, state
from .motion_mc import combine, run_series, verify_score, write_score
from .sampling import Design, delivery
from .study_io import _equal, engine_id, load
from .transport import digest, write_json


def start(folder, design, *, run=False, resume=False, workers=1):
    if type(workers) is not int or not 1 <= workers <= 16:
        raise ValueError("Choose 1..16 workers")
    plan = design.plan()
    engine = engine_id() if run else None
    if resume:
        if not run:
            raise ValueError("Use --resume with --run")
        verify_plan(folder, plan)
    else:
        if folder.exists():
            raise ValueError("Output exists. Choose a new folder or resume the saved design.")
        folder.mkdir(parents=True)
        write_json(folder / "plan.json", plan)
    print(
        f"{plan['comparison_histories']:,} comparison histories + "
        f"{plan['reference_histories']:,} reference histories, {plan['scores']} EGSnrc jobs",
        flush=True,
    )
    if run:
        path = folder / "engine.json"
        if path.exists():
            if load(path) != engine:
                raise ValueError("Engine or PEGS changed. Choose a new output directory.")
        elif (folder / "runs").exists():
            raise ValueError("Missing engine identity for existing runs")
        else:
            write_json(path, engine)
        (folder / "runs").mkdir(exist_ok=True)
    return plan


def verify_plan(folder, plan=None):
    saved = load(folder / "plan.json")
    if plan is None:
        plan = Design(**saved["design"]).plan()
    _equal(plan, saved, "sampling plan")
    return saved


def _stage(path, d, case, workers):
    path.mkdir()
    for j in case["jobs"]:
        p = path / j["folder"]
        p.mkdir()
        m = field_model(state(d, j))
        (p / "model.egsinp").write_text(render(m, "open", j["histories"], j["ranmar"]))
    run_series(path, d, case["jobs"], workers)


def _read(path, d, case, engine, *, create=False):
    if load(path / "engine.json") != engine:
        raise ValueError(f"Different engine for {case['tag']}")
    if {p.name for p in path.glob("part_*")} != {j["folder"] for j in case["jobs"]}:
        raise ValueError(f"Unexpected or missing step for {case['tag']}")
    elapsed = 0.0
    delivered = 0
    records = {}

    def scores(part):
        nonlocal elapsed, delivered
        for j in case["jobs"]:
            if j["part"] != part:
                continue
            p = path / j["folder"]
            g, rec = read_case(field_model(state(d, j)), path, "open", folder=p)
            if (rec["histories"], rec["ranmar"]) != (j["histories"], j["ranmar"]):
                raise ValueError(f"Transport histories or seeds changed in {p}")
            records[p.name] = [digest(p / "run.json"), digest(p / "engine.log")]
            elapsed += rec["wall_s"]
            delivered += rec["histories"]
            yield j["weight"], g

    grids = [combine(scores(part + 1)) for part in range(case["parts"])]
    if delivered != case["histories"]:
        raise ValueError("Recorded history count does not match the study")
    result = combine((1 / len(grids), g) for g in grids)
    target = path / "combined.3ddose"
    if create:
        write_score(target, result)
    else:
        verify_score(target, result)
    info = {
        "sha256": digest(target),
        "records": records,
        "histories": delivered,
        "clinical_use": False,
    }
    if create:
        write_json(path / "score.json", info)
    elif load(path / "score.json") != info:
        raise ValueError(f"Score metadata mismatch for {case['tag']}")
    return result, grids, elapsed


def collect(folder, plan, workers=None):
    """Commit only fully reread repeats. In check mode never launch EGSnrc."""
    root = folder / "runs"
    engine = load(folder / "engine.json")
    if workers is not None and engine != engine_id():
        raise ValueError("Refusing to mix runs from different engines")
    d = delivery(plan["design"]["pattern"], plan["design"]["gap_mm"])
    cases = plan["cases"]
    if {p.name for p in root.iterdir() if not p.name.startswith(".")} - {c["tag"] for c in cases}:
        raise ValueError("Unexpected run directory")
    for k, c in enumerate(cases, 1):
        path = root / c["tag"]
        label = f"[{k}/{len(cases)}] {c['tag']}"
        if path.exists():
            print(label, "verifying", flush=True)
            data = _read(path, d, c, engine)
        elif workers is None:
            raise ValueError(f"Incomplete sampling run. Missing {c['tag']}")
        else:
            print(label, f"{c['states']} positions, {c['histories']:,} histories", flush=True)
            with TemporaryDirectory(dir=root, prefix=".work-") as tmp:
                staged = Path(tmp) / c["tag"]
                try:
                    _stage(staged, d, c, workers)
                    data = _read(staged, d, c, engine, create=True)
                except Exception:
                    failed = folder / "failed"
                    failed.mkdir(exist_ok=True)
                    if staged.exists():
                        staged.rename(failed / (c["tag"] + "-" + Path(tmp).name))
                    raise
                staged.rename(path)
        yield c, data
