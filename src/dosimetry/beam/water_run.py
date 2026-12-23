"""Private native scoring build, bounded IAEA slices, verified offline replay."""

import os
import re
import shutil
import subprocess
import tempfile
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path

import numpy as np

from ..head.transport import digest, write_json
from .a19 import AIR_DENSITY
from .collimation import ALLOY
from .matched_run import INPUT, directory
from .reference import read_json
from .truebeam import stage
from .water import SCORER, restore
from .water_field import origins

FILES = (INPUT, "engine.log", "water.npz")


def environment():
    if not all(os.getenv(v) for v in ("HEN_HOUSE", "EGS_CONFIG")) or not shutil.which(
        "make"
    ):
        raise RuntimeError(
            "Source your EGSnrc environment and install make and the EGSnrc build toolchain"
        )
    house = Path(os.environ["HEN_HOUSE"])
    conf = Path(os.environ["EGS_CONFIG"])
    machine = re.search(r"(?m)^\s*my_machine\s*[:?]?=\s*([\w.-]+)", conf.read_text())
    machine = machine[1] if machine else conf.stem
    template = house / "user_codes/egs_app"
    if not (template / "Makefile").is_file():
        template = Path(os.environ["EGS_HOME"]) / "egs_app"
    hashes = {"scorer": digest(SCORER), "config": digest(conf)}
    for name, rho in (
        ("water_liquid", 1.0),
        ("air_dry_nearsealevel", AIR_DENSITY),
        ("c-552air-equivalentplastic", 1.76),
        (ALLOY, 18.0),
    ):
        path = house / "pegs4/density_corrections/compounds" / (name + ".density")
        if float(path.read_text().splitlines()[1].split()[2]) != rho:
            raise ValueError(f"Unexpected mass density for {name}")
        hashes[name] = digest(path)
    for file in (
        "src/egsnrc.mortran",
        "egs++/egs_advanced_application.cpp",
        "interface/egs_interface2.c",
    ):
        hashes[file] = digest(house / file)
    for lib in (
        "egspp",
        "iaea_phsp_source",
        "egs_transformed_source",
        "egs_ndgeometry",
        "egs_box",
        "egs_genvelope",
        "egs_iplanes",
        "iaea_phsp",
    ):
        for path in sorted((house / "egs++/dso" / machine).glob("lib" + lib + ".*")):
            if path.is_file():
                hashes[path.name] = digest(path)
    for name in ("Makefile", "egs_app.macros", "array_sizes.h"):
        hashes[name] = digest(template / name)
    return template, machine, hashes


def build(home, log, vr=False):
    template, machine, _ = environment()
    folder = home / "egs_app"
    folder.mkdir()
    target = home / "bin" / machine / "egs_app"
    target.parent.mkdir(parents=True)
    for name in ("Makefile", "egs_app.macros", "array_sizes.h"):
        shutil.copyfile(template / name, folder / name)
    if vr:
        base, sep, _ = SCORER.read_text().partition("#ifdef BUILD_APP_LIB")
        if not sep:
            raise RuntimeError("Cannot locate the private scorer entry point")
        (folder / "egs_app.cpp").write_text(
            base + SCORER.with_name("water_vr.cpp").read_text()
        )
        with (folder / "egs_app.macros").open("a") as fp:
            fp.write("\n" + SCORER.with_name("water_vr.macros").read_text())
    else:
        shutil.copyfile(SCORER, folder / "egs_app.cpp")
    with log.open("wb") as fp:
        started = time.monotonic()
        with subprocess.Popen(
            ["make", "EGS_HOME=" + str(home) + os.sep],
            cwd=folder,
            stdout=fp,
            stderr=subprocess.STDOUT,
        ) as run:
            while True:
                try:
                    run.wait(timeout=12)
                    break
                except subprocess.TimeoutExpired:
                    print(
                        f"Compiling scorer | {time.monotonic() - started:.0f} s | {log.stat().st_size:,} log bytes | {log}",
                        flush=True,
                    )
    if run.returncode or not target.is_file():
        raise RuntimeError(f"Building the private EGSnrc scorer failed. See {log}")
    return target


def check_log(path, w, i):
    log = path.read_text(errors="replace")
    score = re.findall(r"(?m)^Water score: (\d+) (\d+) (\d+) (\S+)", log)
    rng = re.search(r"initial seeds\s*=\s*(\d+)\s+(\d+)", log)
    if not (
        len(score) == 1
        and tuple(map(float, score[0]))
        == (1, np.prod(w.shape), w.study.samples, w.study.histories)
        and rng
        and tuple(map(int, rng.groups())) == w.seeds(i)
        and "Transformed IAEA phase space source from tb6x" in log
        and re.search(r"(?m)^ *\d+\s+alloy\s+AE=", log)
        and re.search(
            r"(?m)^ *phsp size\s*=\s*" + str(25 * w.study.histories) + r"\s*$", log
        )
        and "Finished simulation" in log
        and "finishSimulation(egs_app) 0" in log
        and not re.search(
            r"\b(?:fatal|aborting|restarting|recycled)\b|howfar.*error|"
            r"rewind|reached the end of the phase space|reuse the last chunk|error reading|"
            r"failed to|too many iterations|negative step|geometry error|stack overflow|"
            r"\bwarning\s*:|\berror\s*:|input ignored",
            log,
            re.IGNORECASE,
        )
    ):
        raise ValueError(
            f"Check transport, seeds, region offsets, record and block counts in {path}"
        )
    if w.vr:
        native_stats(log, w)
    for name, val in (("Ecut", 0.521), ("Pcut", 0.01)):
        cut = re.search(r"Global " + name + r"\s+(\S+)", log, re.IGNORECASE)
        if not cut or abs(float(cut[1]) - val) > 1.0e-6:
            raise ValueError(f"Unexpected {name} in {path}")


def native_stats(log, w):
    lines = re.findall(r"(?m)^Water VR: (.+)$", log)
    if len(lines) != 1 or len(lines[0].split()) != 8:
        raise ValueError("Missing or ambiguous water transport counters")
    fields = lines[0].split()
    split, xcse, pitch, records, selected, paths, collisions = map(int, fields[:-1])
    cpu = float(fields[-1])
    if (
        (split, xcse) != w.vr
        or pitch != w.pitch
        or records != w.study.histories
        or not 0 <= selected <= records
        or paths != records + (split - 1) * selected
        or (split == 1 and selected)
        or (xcse == 1 and collisions)
        or collisions < 0
        or not np.isfinite(cpu)
        or cpu <= 0
    ):
        raise ValueError("Invalid transport counts, factors or clock")
    return {
        "records": records,
        "split_records": selected,
        "paths": paths,
        "enhanced_events": collisions,
        "cpu_s": cpu,
    }


def unpack(w, path):
    n = int(np.prod(w.shape))
    if path.stat().st_size != 8 * (n + 48 * w.shape[0]):
        raise ValueError("Incomplete water or side-current scores")
    data = np.fromfile(path, dtype=np.float64)
    # A narrow beam can have valid zero-deposit jobs. Keep those jobs in
    # every denominator after checking the exact source and native counts.
    if not np.all(np.isfinite(data)) or np.any(data < 0):
        raise ValueError("Invalid water scores")
    dose = data[:n].reshape(w.shape)
    step = np.diff(w.xy)
    # Unit density water. MeV to Gy g, mm^3 to cm^3, per original input record.
    dose *= (
        1.602176634e-10
        * 1000
        / (w.dz * step[:, None] * step[None, :] * w.study.histories)
    )
    return dose, data[n:].reshape(-1, 3, 4, 2, 2)


def check_job(w, out, i):
    folder = directory(out, i)
    r = read_json(folder / "completed.json")
    if (
        (folder / INPUT).read_text() != w.render(i)
        or r["sha256"] != {name: digest(folder / name) for name in FILES}
        or r["ranmar"] != list(w.seeds(i))
        or r["engine"] != digest(out / "engine.json")
        or r["study"] != digest(out / "study.json")
    ):
        raise ValueError(f"Changed water job or configuration in {folder}")
    s, j = w.job(i)
    src = r["source"]
    if (
        src["input_sha256"] != s.beam.sha256
        or (src["start_record"], src["stop_record"]) != s.interval(j)
        or sum(src["counts"].values()) != w.study.histories
    ):
        raise ValueError(f"Source interval mismatch in {folder}")
    check_log(folder / "engine.log", w, i)
    return folder / "water.npz"


def _run(w, out, i, app):
    folder = directory(out, i)
    s, j = w.job(i)
    t = time.monotonic()
    with tempfile.TemporaryDirectory(prefix="water_", dir="/tmp") as home:
        work = Path(home) / "egs_app"
        work.mkdir()
        (work / INPUT).write_text(w.render(i))
        src = stage(s.beam, s.interval(j)[0], s.histories, work)
        if w.vr:
            (work / "water.cfg").write_text(f"{w.vr[0]} {w.vr[1]} {w.pitch}\n")
        hist, seen = origins(work, s.histories)
        log = folder / "engine.log"
        with log.open("wb") as fp:
            run = subprocess.run(
                [app, "-i", "model"],
                env=dict(os.environ, EGS_HOME=home + os.sep),
                cwd=work,
                stdout=fp,
                stderr=subprocess.STDOUT,
                check=False,
            )
        if run.returncode or not (work / "energy.bin").exists():
            raise RuntimeError(f"EGSnrc failed ({run.returncode}). See {log}")
        check_log(log, w, i)
        dose, sides = unpack(w, work / "energy.bin")
        np.savez_compressed(
            folder / "water.npz", dose=dose, sides=sides, origins=hist, seen=seen
        )
    tmp = folder / "completed.tmp"
    write_json(
        tmp,
        {
            "source": src,
            "elapsed_s": time.monotonic() - t,
            "ranmar": list(s.seeds(j)),
            "engine": digest(out / "engine.json"),
            "study": digest(out / "study.json"),
            "sha256": {name: digest(folder / name) for name in FILES},
        },
    )
    tmp.replace(folder / "completed.json")


def execute(w, out, workers, *, app=None):
    if type(workers) != int or not 1 <= workers <= 64:
        raise ValueError("Use 1 to 64 workers")
    if w != restore(out):
        raise ValueError("Water study does not match saved settings")
    todo = []
    for i in range(w.njobs):
        folder = directory(out, i)
        if (folder / INPUT).read_text() != w.render(i):
            raise ValueError(f"Changed deck in {folder}")
        if (folder / "completed.json").exists():
            check_job(w, out, i)
        else:
            todo.append(i)
    if not todo:
        return
    for s in {w.job(i)[0] for i in todo}:
        s.beam.verify()

    version = out / "engine.json"
    info = environment()[2]
    if version.exists() and read_json(version) != info:
        raise ValueError(
            "EGSnrc build or material data changed. Use a new output folder."
        )
    write_json(version, info)
    if app is None:
        print(
            f"Compiling private EGSnrc water scorer … build log in {out / 'build.log'}",
            flush=True,
        )
        with tempfile.TemporaryDirectory(prefix="score_", dir="/tmp") as tmp:
            if w.vr:
                private = build(Path(tmp), out / "build.log", vr=True)
            else:
                private = build(Path(tmp), out / "build.log")
            _pool(w, out, workers, private, todo)
    else:
        _pool(w, out, workers, app, todo)


def _progress(log, wall_start):
    if not log.exists() or log.stat().st_mtime < wall_start:
        return 0
    with log.open("rb") as fp:
        fp.seek(max(0, os.fstat(fp.fileno()).st_size - 4096))
        marks = re.findall(rb"Water progress (\d+)", fp.read())
    return int(marks[-1]) if marks else 0


def _pool(w, out, workers, app, todo):
    n = w.study.histories
    start = time.monotonic()
    wall_start = time.time()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = {pool.submit(_run, w, out, i, app): i for i in todo}
        waiting = set(jobs)
        while waiting:
            done, waiting = wait(waiting, timeout=10, return_when=FIRST_COMPLETED)
            try:
                for f in done:
                    f.result()
            except Exception:
                for f in waiting:
                    f.cancel()
                raise
            partial = sum(
                _progress(directory(out, jobs[f]) / "engine.log", wall_start)
                for f in waiting
                if f.running()
            )
            count = (len(todo) - len(waiting)) * n + partial
            rate = count / max(time.monotonic() - start, 1e-6)
            eta = f"{(len(todo) * n - count) / rate:.0f}s" if rate else "pending"
            print(
                f"[{w.njobs - len(waiting)}/{w.njobs}] {out.name} | {count:,}/{len(todo) * n:,} new records | {rate:,.0f} records/s | ETA {eta}",
                flush=True,
            )
