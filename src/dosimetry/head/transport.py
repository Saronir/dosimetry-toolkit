"""Isolated, independent egs_app jobs. Require a completed engine log AND a valid score."""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from pathlib import Path

import numpy as np

from ..dose import read_3ddose
from .deck import render
from .model import default_model, grid_mm

FIELDS = tuple(default_model()["fields"])


def write_json(path, obj):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def digest(path):
    h = sha256()
    with Path(path).open("rb") as fp:
        for chunk in iter(lambda: fp.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def seeds_for(name, seed):
    # Running a case in isolation must reproduce the same stream as a suite.
    return seed, 9373 + FIELDS.index(name)


def executable():
    app = shutil.which("egs_app")
    if not app:
        raise RuntimeError(
            "egs_app missing from PATH. Source your EGSnrc setup and build egs_app, "
            "or omit --run to generate inputs and geometric checks only."
        )
    house = os.environ.get("HEN_HOUSE")
    if not house or not Path(house).is_dir():
        raise RuntimeError("HEN_HOUSE missing. Source your EGSnrc shell setup.")
    pegs = Path(house) / "pegs4/data/700icru.pegs4dat"
    if not pegs.is_file():
        raise RuntimeError(f"Expected the stock PEGS file at {pegs}")
    return str(Path(app).absolute()), pegs


def check_log(log, name, histories, seeds, sad_mm, *, phantom=None):
    """Do not treat status zero or file creation by itself as a completed job."""
    if re.search(
        r"(?im)fatal|segmentation fault|\bwarning\s*:|\berror\s*:|too many iterations|"
        r"negative step|geometry error|stack overflow|failed to|is not a rotation",
        log,
    ):
        raise ValueError("Engine reported a warning or failure. Inspect engine.log")
    target = "water" if phantom is None else "phantom"
    if phantom is not None:
        loaded = re.findall(r"(?m)^Using medium (\S+) as mednum \d+", log)
        if loaded != phantom["media"] or "failed reading" in log.lower():
            raise ValueError("EGSnrc did not load the expected phantom media or densities")
    finish = re.search(r"finishSimulation\(egs_app\)\s+([+-]?\d+)", log)
    if (
        not finish
        or int(finish[1]) != 0
        or "Finished simulation" not in log
        or f"Writing dose data for {target}" not in log
        or f"synthetic_{name}.3ddose" not in log
    ):
        raise ValueError("Incomplete egs_app run or wrong scoring object")
    required = ["H2O700ICRU"] if phantom is None else phantom["media"]
    for medium in (*required, "AIR700ICRU", "W700ICRU"):
        if not re.search(rf"(?m)^\s*\d+\s+{medium}\s+AE=", log):
            raise ValueError(f"Missing expected medium {medium}")
    rng = re.search(r"initial seeds\s*=\s*(\d+)\s+(\d+)", log)
    if not rng or tuple(map(int, rng.groups())) != tuple(seeds):
        raise ValueError("RANMAR seeds differ from input")
    for item, value in (("Pcut", 0.01), ("Ecut", 0.7)):
        found = re.search(rf"Global {item}\s+([0-9.eE+\-]+)", log, re.I)
        if not found or not math.isclose(float(found[1]), value, rel_tol=1e-6):
            raise ValueError(f"Unexpected {item}")
    last = re.search(r"last case\s*=\s*(\d+)\s+fluence\s*=\s*([0-9.eE+\-]+)", log)
    if not last or int(last[1]) != histories:
        raise ValueError("Scored history count differs from input")
    fluence = float(last[2])
    if not math.isclose(fluence, histories / (sad_mm / 10) ** 2, rel_tol=1e-5):
        raise ValueError("Unexpected collimated-source normalization")
    return fluence


def checked_grid(m, path, *, centered=False):
    grid = read_3ddose(path)
    for coord, edges in zip((grid.x, grid.y, grid.z), grid_mm(m, centered=centered)):
        if coord.shape != edges.shape or not np.allclose(coord * 10, edges, atol=0.001, rtol=6e-6):
            raise ValueError("Scoring grid differs from water geometry")
    if not np.any(grid.dose > 0):
        raise ValueError(
            "No water energy deposition recorded. Increase histories and inspect the log."
        )
    return grid


def run_field(
    m, out, name, histories, seed, app, *, folder=None, seed_pair=None, gantry=None, phantom=None
):
    folder = Path(out) / name if folder is None else Path(folder)
    src = folder / "model.egsinp"
    scorer = "synthetic_" + name
    dose = folder / (scorer + ".3ddose")
    log = folder / "engine.log"
    seeds = seeds_for(name, seed) if seed_pair is None else seed_pair
    if src.read_text() != render(m, name, histories, seeds, gantry=gantry, phantom=phantom):
        raise ValueError("Staged model differs from the requested simulation")
    if dose.exists() or log.exists():
        raise FileExistsError("Use a fresh directory to avoid confusing old and new simulations")
    start = time.monotonic()
    # egs_app writes <scorer>.3ddose in EGS_HOME/egs_app. Keep each run private
    # and short, even when the user's project path contains spaces.
    with tempfile.TemporaryDirectory(prefix="dmc_", dir="/tmp") as home:
        work = Path(home) / "egs_app"
        work.mkdir()
        shutil.copyfile(src, work / src.name)
        if phantom is not None:
            staged = Path(home) / "phantom.egsphant"
            shutil.copyfile(Path(out) / "phantom.egsphant", staged)
            if digest(staged) != phantom["egsphant_sha256"]:
                raise ValueError("Staged phantom differs from the requested arc")
        env = dict(os.environ, EGS_HOME=home + os.sep)
        with log.open("xb") as f:
            finished = subprocess.run(
                [app, "-i", "model", "-p", "700icru"],
                cwd=work,
                env=env,
                stdout=f,
                stderr=subprocess.STDOUT,
            )
        if finished.returncode:
            raise RuntimeError(f"egs_app exited {finished.returncode}. See {log}")
        try:
            fluence = check_log(
                log.read_text(errors="replace"),
                name,
                histories,
                seeds,
                m["sad_mm"],
                phantom=phantom,
            )
            grid = checked_grid(m, work / dose.name, centered=gantry is not None)
        except (OSError, ValueError) as exc:
            raise RuntimeError(f"{name} score rejected. {exc} See {log}") from exc
        shutil.copyfile(work / dose.name, dose)
    record = dict(
        field=name,
        histories=histories,
        ranmar=list(seeds),
        wall_s=time.monotonic() - start,
        engine_fluence=fluence,
        deck_sha256=digest(src),
        dose_sha256=digest(dose),
        dose_file=dose.name,
        nonzero_voxels=int(np.count_nonzero(grid.dose)),
    )
    if phantom is not None:
        record["phantom_sha256"] = phantom["egsphant_sha256"]
    write_json(folder / "run.json", record)
    return record


def run_all(m, out, names, histories, seed, workers):
    if type(workers) is not int or not 1 <= workers <= len(FIELDS):
        raise ValueError("Use between 1 and 5 workers for independent fields")
    app, pegs = executable()
    write_json(
        out / "engine.json",
        {
            "engine": "egs_app",
            "executable_sha256": digest(app),
            "pegs": pegs.name,
            "pegs_sha256": digest(pegs),
            "workers": min(workers, len(names)),
        },
    )
    jobs = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for name in names:
            jobs[pool.submit(run_field, m, out, name, histories, seed, app)] = name
        for future in as_completed(jobs):
            record = future.result()
            print(
                f"{record['field']:8}  {histories:,} histories  {record['wall_s']:.2f} s",
                flush=True,
            )
    return {jobs[job]: job.result() for job in jobs}
