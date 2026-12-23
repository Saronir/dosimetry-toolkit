"""Stage independent replicas of the correlated A19 job in isolated EGS_HOME trees."""

import os
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict
from pathlib import Path

from ..head.transport import digest, write_json
from .a19 import AIR_DENSITY
from .collimation import ALLOY, EDGES, LAYERS, Field
from .matched import NAMES, Study, render
from .matched_stats import read_job
from .reference import read_json
from .truebeam import BATCH, PRIMARY, Beam, stage

INPUT = "model.egsinp"
FILES = (INPUT, "engine.log", "model.egsdat")
SCHEMA = "dosimetry.a19_study.v1"
TB_SCHEMA = "dosimetry.a19_study.iaea.v1"


def directory(out, index):
    return out / f"job-{index + 1:03d}"


def manifest(study):
    settings = asdict(study)
    if study.beam:
        field = settings["beam"]["field"]
        field["jaws_mm"] = list(field["jaws_mm"])
        field["tips_mm"] = list(map(list, field["tips_mm"]))
        source = {
            "name": "IAEA TrueBeam 6X cylindrical",
            "target_z_cm": -110,
            "ssd_cm": 100,
            "axes": "x=-Y, y=X, z=Z-110 cm",
            "original_primaries": PRIMARY,
            "records_per_block": BATCH,
            "source_intervals_zero_based_half_open": [
                list(study.interval(i)) for i in range(study.repeats)
            ],
            "layers_from_target_mm": LAYERS,
            "leaf_edges_mm_at_100cm": list(EDGES),
            "alloy": ALLOY,
            "head": "static focused approximation",
        }
    else:
        del settings["beam"]
        source = "synthetic monoenergetic photons, SSD 100 cm, 10x10 cm at surface"
    return {
        "schema": TB_SCHEMA if study.beam else SCHEMA,
        "settings": settings,
        "dose_masses_g": dict(zip(NAMES, study.masses())),
        "source": source,
        "depth_mm": 100,
        "research_only": True,
    }


def prepare(study, out):
    out.mkdir(parents=True, exist_ok=False)
    for i in range(study.repeats):
        folder = directory(out, i)
        folder.mkdir()
        (folder / INPUT).write_text(render(study, i))
    write_json(out / "study.json", manifest(study))
    if study.beam:
        from .matched_plot import collimation

        collimation(out / "collimation.png", study.beam.field)


def restore(out):
    meta = read_json(out / "study.json")
    if not isinstance(meta, dict) or meta.get("schema") not in (SCHEMA, TB_SCHEMA):
        raise ValueError("Unknown A19 study format")
    options = meta["settings"].copy()
    if meta["schema"] == TB_SCHEMA:
        beam = options["beam"].copy()
        beam["field"] = Field(**beam["field"])
        options["beam"] = Beam(**beam)
    study = Study(**options)
    if meta != manifest(study):
        raise ValueError("Study settings and geometry do not agree")
    return study


def engine(truebeam=False):
    app = shutil.which("egs_chamber")
    if not app or not os.environ.get("HEN_HOUSE"):
        raise RuntimeError("Source EGSnrc and build egs_chamber first")
    house = Path(os.environ["HEN_HOUSE"])
    data = house / "pegs4/density_corrections/compounds"
    hashes = {"egs_chamber": digest(app)}
    for name, rho in (
        ("water_liquid", 1.0),
        ("air_dry_nearsealevel", AIR_DENSITY),
        ("c-552air-equivalentplastic", 1.76),
        *([(ALLOY, 18.0)] if truebeam else []),
    ):
        path = data / (name + ".density")
        if float(path.read_text().splitlines()[1].split()[2]) != rho:
            raise ValueError(f"Unexpected EGSnrc mass density for {name}")
        hashes[name] = digest(path)
    return str(Path(app).absolute()), hashes


def check_job(study, i, folder):
    if (folder / INPUT).read_text() != render(study, i):
        raise ValueError(f"Changed input in {folder}")
    receipt = read_json(folder / "completed.json")
    if receipt.get("ranmar") != list(study.seeds(i)) or receipt.get("sha256") != {
        key: digest(folder / key) for key in FILES
    }:
        raise ValueError(f"Seed or file mismatch in {folder}")
    if study.beam:
        source = receipt["source"]
        if (
            source["input_sha256"] != study.beam.sha256
            or (source["start_record"], source["stop_record"]) != study.interval(i)
            or sum(source["counts"].values()) != study.histories
        ):
            raise ValueError(f"Source slice mismatch in {folder}")
    return receipt


def _run(study, i, folder, app):
    src = folder / INPUT
    deck = render(study, i)
    if src.read_text() != deck:
        raise ValueError(f"Changed input in {folder}")
    start = time.monotonic()
    # Short, separate paths also prevent the engine from loading stale restart files.
    with tempfile.TemporaryDirectory(prefix="dmc_", dir="/tmp") as home:
        work = Path(home) / "egs_chamber"
        work.mkdir()
        (work / INPUT).write_text(deck)
        if study.beam:
            source = stage(study.beam, study.interval(i)[0], study.histories, work)
        with (folder / "engine.log").open("wb") as log:
            run = subprocess.run(
                [app, "-i", "model"],
                check=False,
                cwd=work,
                env=dict(os.environ, EGS_HOME=home + os.sep),
                stdout=log,
                stderr=subprocess.STDOUT,
            )
        state = work / "model.egsdat"
        if run.returncode or not state.is_file():
            raise RuntimeError(
                f"egs_chamber failed ({run.returncode}). See {folder}/engine.log"
            )
        shutil.copyfile(state, folder / state.name)
    read_job(folder, study, i)
    receipt = {
        "ranmar": list(study.seeds(i)),
        "elapsed_s": time.monotonic() - start,
        "sha256": {key: digest(folder / key) for key in FILES},
    }
    if study.beam:
        receipt["source"] = source
    temp = folder / "completed.tmp"
    write_json(temp, receipt)
    temp.replace(folder / "completed.json")


def execute(study, out, workers):
    if type(workers) is not int or not 1 <= workers <= 64:
        raise ValueError("Use 1 to 64 workers")
    if study != restore(out):
        raise ValueError("Cannot mix study settings")
    app, hashes = engine(study.beam is not None)
    version = out / "engine.json"
    if version.exists():
        if read_json(version) != hashes:
            raise ValueError(
                "Engine or density files changed. Use a new output directory."
            )
    else:
        if any(out.glob("job-*/completed.json")):
            raise ValueError("Missing engine information")
        write_json(version, hashes)
    todo = []
    for i in range(study.repeats):
        folder = directory(out, i)
        if (folder / "completed.json").exists():
            check_job(study, i, folder)
        else:
            todo.append(i)
    if todo and study.beam:
        study.beam.verify()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(_run, study, i, directory(out, i), app): i for i in todo}
        for n, result in enumerate(as_completed(jobs), study.repeats - len(todo) + 1):
            result.result()
            print(
                f"[{n}/{study.repeats}] {directory(out, jobs[result]).name} finished",
                flush=True,
            )
