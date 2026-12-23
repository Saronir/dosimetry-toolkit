"""Run, resume and audit fixed-room water and CT scores for the synthetic arc viewer."""

from __future__ import annotations

import json
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict
from pathlib import Path

import numpy as np

from .analysis import read_case
from .arc import N, Spec, description, job_input, playback
from .ct import CT_ARC, PHANTOM, REPORT, VOXELS, copy_phantom, verify_phantom
from .motion_mc import combine, verify_score, write_score
from .study_io import engine_id
from .transport import digest, executable, run_field, write_json

LAYERS = "layers.f32"
COMBINED = "combined.3ddose"


def read(path):
    return json.loads(path.read_text())


def folder(root, job):
    return root / f"step-{job['step']:03d}"


def score(root, spec, job, phantom=None):
    m, deck = job_input(spec, job, phantom)
    path = folder(root, job)
    if (path / "model.egsinp").read_text() != deck:
        raise ValueError(f"Wrong deck for {path.name}")
    grid, record = read_case(
        m, root, "open", folder=path, gantry=job["gantry_deg"], phantom=phantom
    )
    if (
        record["ranmar"] != job["ranmar"]
        or record["histories"] != spec.histories
        or record["nonzero_voxels"] != int(np.count_nonzero(grid.dose))
        or not np.isclose(record["engine_fluence"], spec.histories / 10000, atol=0, rtol=1e-5)
    ):
        raise ValueError(f"Wrong run record for {path.name}")
    return grid


def _step(root, spec, job, app, phantom):
    dest = folder(root, job)
    if dest.exists():
        score(root, spec, job, phantom)
        return "reused"
    # Only completed jobs are visible to --resume. Keep an unsuccessful log for diagnosis.
    tmp = Path(tempfile.mkdtemp(dir=root, prefix="." + dest.name + "-"))
    m, deck = job_input(spec, job, phantom)
    (tmp / "model.egsinp").write_text(deck)
    if app:
        run_field(
            m,
            root,
            "open",
            spec.histories,
            spec.seed,
            app,
            folder=tmp,
            seed_pair=job["ranmar"],
            gantry=job["gantry_deg"],
            phantom=phantom,
        )
    tmp.rename(dest)
    return "scored" if app else "prepared"


def accumulate(layers, jobs, mu):
    """Piecewise MU-linear within a midpoint interval, constant over beam holds."""
    if (
        not jobs
        or len(layers) != len(jobs)
        or not np.isfinite(mu)
        or not 0 <= mu <= jobs[-1]["mu1"]
    ):
        raise ValueError("Invalid layer count or MU")
    out = np.zeros_like(layers[0], dtype=float)
    for layer, job in zip(layers, jobs, strict=True):
        fraction = (mu - job["mu0"]) / (job["mu1"] - job["mu0"])
        if fraction <= 0:
            break
        out += np.asarray(layer, dtype=float) * min(1.0, fraction)
    return out


def read_layers(root, meta):
    path = root / LAYERS
    size = len(meta["jobs"]) * N**3 * 4
    if path.stat().st_size != size or digest(path) != meta["layers_sha256"]:
        raise ValueError("Wrong layer size or checksum")
    layers = np.memmap(path, dtype="<f4", mode="r", shape=(len(meta["jobs"]), N, N, N))
    if (
        not np.isfinite(layers).all()
        or layers.min() < 0
        or not np.all(layers.max(axis=(1, 2, 3)) > 0)
    ):
        raise ValueError("Invalid dose increment")
    if abs(accumulate(layers, meta["jobs"], meta["total_mu"]).max() - 1) > 1e-6:
        raise ValueError("Wrong final peak")
    return layers


def _combine(root, spec, meta, *, verify):
    jobs = meta["jobs"]

    # Stream native files one volume at a time. Keep the compact increments on disk.
    def scores():
        for job in jobs:
            yield job["weight"], score(root, spec, job, meta.get("phantom"))

    grid = combine(scores())
    peak = float(grid.dose.max())
    path = root / LAYERS
    if verify:
        verify_score(root / COMBINED, grid)
        if meta["peak"] != peak:
            raise ValueError("Wrong peak")
        layers = read_layers(root, meta)
    else:
        temp = Path(tempfile.mkdtemp(dir=root, prefix=".sum-"))
        write_score(temp / COMBINED, grid)
        layers = np.memmap(temp / LAYERS, dtype="<f4", mode="w+", shape=(len(jobs), N, N, N))
    for i, (weight, g) in enumerate(scores()):
        values = (g.dose * (weight / peak)).astype("<f4")
        if verify:
            if not np.array_equal(layers[i], values):
                raise ValueError(f"Layer {i} differs from its native score")
        else:
            layers[i] = values
    final = accumulate(layers, jobs, meta["total_mu"])
    if not np.allclose(final, grid.dose / peak, rtol=1e-7, atol=1e-10):
        raise ValueError("Playback and combined score disagree")
    if not verify:
        layers.flush()
        del layers
        for name in (COMBINED, LAYERS):
            (temp / name).replace(root / name)
        temp.rmdir()
        meta.update(peak=peak, layers_sha256=digest(path))


def _playback(root, spec, meta, *, verify):
    with tempfile.TemporaryDirectory() as tmp:
        playback(Path(tmp), spec)
        for name in ("machine.xml", "delivery.csv"):
            key = name.split(".")[0] + "_sha256"
            source = Path(tmp) / name
            if verify:
                if digest(root / name) != meta[key] or digest(source) != meta[key]:
                    raise ValueError(f"Mismatched {name}")
            else:
                (root / name).write_bytes(source.read_bytes())
                meta[key] = digest(root / name)


def verify_arc(root, *, display_only=False):
    root = Path(root)
    meta = read(root / "arc.json")
    spec = Spec(**meta["spec"])
    mode = meta["mode"]
    if mode not in ("geometry", "transport") or meta["clinical_use"] is not False:
        raise ValueError("Unsupported arc mode")
    phantom = meta.get("phantom")
    if meta["schema"] == CT_ARC:
        if phantom is None:
            raise ValueError("Missing phantom binding")
        verify_phantom(root, phantom)
    elif "phantom" in meta or any((root / f).exists() for f in (REPORT, PHANTOM, VOXELS)):
        raise ValueError("Water run cannot include a CT phantom")
    expected = description(spec, mode, phantom)
    if any(meta[k] != v for k, v in expected.items()):
        raise ValueError("Arc description or interval schedule does not match")
    _playback(root, spec, meta, verify=True)
    if mode == "transport":
        engine = meta["engine"]
        if engine["engine"] != "egs_app" or any(
            len(engine[k]) != 64 for k in ("executable_sha256", "pegs_sha256")
        ):
            raise ValueError("Missing engine fingerprint")
        if not np.isfinite(meta["peak"]) or meta["peak"] <= 0:
            raise ValueError("Invalid peak")
    elif any(k in meta for k in ("layers_sha256", "peak", "engine")) or any(
        (root / f).exists() for f in (LAYERS, COMBINED)
    ):
        raise ValueError("Geometry preview includes unverified transport data")
    if display_only:
        if mode == "transport":
            read_layers(root, meta)
        return meta
    design = read(root / "design.json")
    if design != _design(spec, meta.get("engine"), phantom):
        raise ValueError("Inconsistent engine or arc design")
    if set(root.glob("step-*")) != {folder(root, j) for j in meta["jobs"]}:
        raise ValueError("Incorrect set of step folders")
    if mode == "transport":
        _combine(root, spec, meta, verify=True)
    else:
        for j in meta["jobs"]:
            d = folder(root, j)
            if (
                set(d.iterdir()) != {d / "model.egsinp"}
                or (d / "model.egsinp").read_text() != job_input(spec, j, phantom)[1]
            ):
                raise ValueError("Wrong preview deck or unexpected score")
    return meta


def _design(spec, engine, phantom):
    obj = dict(spec=asdict(spec), engine=engine)
    if phantom is not None:
        obj["phantom"] = phantom
    return obj


def execute(root, spec=None, *, run=False, resume=False, workers=1, phantom_dir=None):
    if resume and not run:
        raise ValueError("Resume requires --run")
    if type(workers) is not int or not 1 <= workers <= 16:
        raise ValueError("Workers must be in [1,16]")
    root = Path(root)
    design = root / "design.json"
    engine = engine_id() if run else None
    if resume:
        saved = read(design)
        if saved["engine"] != engine or (spec is not None and asdict(spec) != saved["spec"]):
            raise ValueError("Resume requires the same transport design, executable and PEGS data")
        if phantom_dir is not None:
            raise ValueError("Resume uses the saved phantom. Omit --phantom")
        phantom = saved.get("phantom")
        if phantom is not None:
            verify_phantom(root, phantom)
        elif any((root / f).exists() for f in (REPORT, PHANTOM, VOXELS)):
            raise ValueError("Unexpected phantom files for a water run")
        spec = Spec(**saved["spec"])
        if (root / "arc.json").exists():
            return verify_arc(root)
    else:
        spec = spec or Spec()
        if phantom_dir is not None:
            verify_phantom(phantom_dir)
        root.mkdir(parents=True, exist_ok=False)
        phantom = None if phantom_dir is None else copy_phantom(phantom_dir, root)
        write_json(design, _design(spec, engine, phantom))
    meta = description(spec, "transport" if run else "geometry", phantom)
    jobs = meta["jobs"]
    app = executable()[0] if run else None
    if set(root.glob("step-*")) - {folder(root, j) for j in jobs}:
        raise ValueError("Unexpected step folder")
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(_step, root, spec, j, app, phantom): j for j in jobs}
        try:
            for i, future in enumerate(as_completed(futures), 1):
                print(
                    f"[{i}/{len(jobs)}] Step {futures[future]['step']:03d} {future.result()}",
                    flush=True,
                )
        except BaseException:
            for task in futures:
                task.cancel()
            raise
    if phantom is not None:
        verify_phantom(root, phantom)
    _playback(root, spec, meta, verify=False)
    if run:
        if engine_id() != engine:
            raise ValueError("Engine or PEGS data changed during run")
        meta["engine"] = engine
        _combine(root, spec, meta, verify=False)
    tmp = root / ".arc.json.tmp"
    write_json(tmp, meta)
    tmp.replace(root / "arc.json")
    return meta
