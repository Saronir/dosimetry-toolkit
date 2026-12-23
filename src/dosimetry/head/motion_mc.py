"""Generate independent EGSnrc subfields and combine native scores by delivered MU."""

from __future__ import annotations

import json
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np

from ..dose import DoseGrid, read_3ddose
from .analysis import read_case
from .deck import render
from .motion import (
    PATTERNS,
    exposure,
    field_model,
    playback,
    samples,
    state,
    trajectory,
)
from .transport import digest, executable, run_field, write_json


def schedule(pattern, steps, seed, histories):
    d = trajectory(pattern)
    jobs = list(samples(d, steps))
    for k, s in enumerate(jobs):
        s.update(
            folder=f"step_{k:03d}",
            ranmar=[seed, 12000 + 300 * PATTERNS.index(pattern) + k],
            histories=histories,
        )
    if not np.isclose(sum(j["weight"] for j in jobs), 1, rtol=0, atol=1e-12):
        raise ValueError("Missing MU")
    return d, jobs


def prepare(folder, pattern, steps, seed, histories):
    d, jobs = schedule(pattern, steps, seed, histories)
    folder.mkdir()
    playback(d, folder)
    write_json(
        folder / "schedule.json",
        dict(
            schema="synthetic_mlc.v1",
            pattern=pattern,
            steps=steps,
            seed=seed,
            histories_per_step=histories,
            total_mu=float(d.mu[-1]),
            total_histories=histories * len(jobs),
            time_s=d.time.tolist(),
            cumulative_mu=d.mu.tolist(),
            tips_mm=d.tips.tolist(),
            delivery_sha256=digest(folder / "delivery.csv"),
            machine_sha256=digest(folder / "machine.xml"),
            jobs=jobs,
        ),
    )
    xy = np.arange(-60.0, 60.0, 0.5) + 0.25
    exact = exposure(d, xy, xy)
    approx = exposure(d, xy, xy, jobs)
    np.savez_compressed(folder / "fluence.npz", xy_mm=xy, exact_mu=exact, midpoint_mu=approx)
    error = approx - exact
    write_json(
        folder / "geometry.json",
        dict(
            exact_area_mu_mm2=float(exact.sum() * 0.25),
            max_abs_error_mu=float(np.abs(error).max()),
            rms_error_mu=float(np.sqrt(np.mean(error**2))),
            blocked_motion_intervals=int(np.count_nonzero(np.diff(d.mu) == 0)),
        ),
    )
    for j in jobs:
        p = folder / j["folder"]
        p.mkdir()
        m = field_model(state(d, j))
        (p / "model.egsinp").write_text(render(m, "open", histories, j["ranmar"]))
    return d, jobs


def run_series(folder, d, jobs, workers):
    app, pegs = executable()
    write_json(
        folder / "engine.json",
        dict(engine="egs_app", executable_sha256=digest(app), pegs_sha256=digest(pegs)),
    )
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tasks = [
            pool.submit(
                run_field,
                field_model(state(d, j)),
                folder,
                "open",
                j["histories"],
                j["ranmar"][0],
                app,
                folder=folder / j["folder"],
                seed_pair=j["ranmar"],
            )
            for j in jobs
        ]
        for finished, task in enumerate(as_completed(tasks), 1):
            task.result()
            if finished == len(tasks) or finished % 5 == 0:
                print(f"{folder.name}   {finished}/{len(tasks)} EGSnrc scores", flush=True)


def combine(scores):
    """Average scores per identical source fluence. Propagate independent absolute errors."""
    total = 0.0
    result = None
    for weight, g in scores:
        if not np.isfinite(weight) or weight <= 0:
            raise ValueError("Invalid MU weight")
        if result is None:
            result = DoseGrid(
                g.x.copy(),
                g.y.copy(),
                g.z.copy(),
                np.zeros_like(g.dose, dtype=float),
                np.zeros_like(g.dose, dtype=float),
            )
        if not all(np.array_equal(a, b) for a, b in zip((g.x, g.y, g.z), (result.x, result.y, result.z))):
            raise ValueError("Water grids differ")
        total += weight
        result.dose += weight * g.dose
        result.rel_unc += (weight * g.dose * g.rel_unc) ** 2
    if result is None or not np.isclose(total, 1, atol=1e-12, rtol=0):
        raise ValueError("MU fractions must sum to one")
    result.rel_unc = np.divide(
        np.sqrt(result.rel_unc), result.dose, out=np.ones_like(result.dose), where=result.dose > 0
    )
    return result


def reopen(folder):
    meta = json.loads((folder / "schedule.json").read_text())
    pattern = meta["pattern"]
    d, jobs = schedule(pattern, meta["steps"], meta["seed"], meta["histories_per_step"])
    if (
        meta["schema"] != "synthetic_mlc.v1"
        or meta["jobs"] != jobs
        or meta["total_mu"] != d.mu[-1]
        or meta["total_histories"] != len(jobs) * meta["histories_per_step"]
        or d.time.tolist() != meta["time_s"]
        or d.mu.tolist() != meta["cumulative_mu"]
        or d.tips.tolist() != meta["tips_mm"]
        or digest(folder / "delivery.csv") != meta["delivery_sha256"]
        or digest(folder / "machine.xml") != meta["machine_sha256"]
    ):
        raise ValueError("Schedule or playback data changed")

    def verified():
        for j in jobs:
            g, record = read_case(field_model(state(d, j)), folder, "open", folder=folder / j["folder"])
            if record["histories"] != j["histories"] or record["ranmar"] != j["ranmar"]:
                raise ValueError("Inconsistent step histories or seeds")
            yield j["weight"], g

    return combine(verified())


def write_score(path, g):
    with path.open("x") as fp:
        fp.write(" ".join(map(str, g.dose.shape[::-1])) + "\n")
        for a in (g.x, g.y, g.z, g.dose, g.rel_unc):
            np.savetxt(fp, a.reshape(-1, 1), fmt="%.17g")
    verify_score(path, g)


def verify_score(path, g):
    other = read_3ddose(path)
    for key in ("x", "y", "z", "dose", "rel_unc"):
        if not np.array_equal(getattr(other, key), getattr(g, key)):
            raise ValueError(f"Combined {key} differs from the recomputed result")


def finish(folder):
    g = reopen(folder)
    path = folder / "combined.3ddose"
    write_score(path, g)
    write_json(
        folder / "score.json",
        dict(
            combined_sha256=digest(path),
            max_per_fluence=float(g.dose.max()),
            units="EGSnrc dose per common source fluence, weighted by relative MU",
            clinical_use=False,
            uncertainty="independent subfields, no quadrature error included",
        ),
    )
    return g
