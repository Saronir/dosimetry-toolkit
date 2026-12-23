"""Synthetic arc invariants. Native transport is opt-in."""

import csv
import json
import math
import os
import re
import shutil
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from dosimetry.dose import read_3ddose
from dosimetry.head.analysis import read_case
from dosimetry.head.arc import Spec, frames, job_input, model, mu, pose, schedule
from dosimetry.head.arc_io import accumulate, execute, read_layers, verify_arc
from dosimetry.head.deck import render
from dosimetry.head.model import default_model, grid_mm
from dosimetry.head.room import rotation
from dosimetry.head.transport import check_log, executable, run_field

DEMO = Path(__file__).resolve().parents[1] / "simulations/arc/demo"
native = pytest.mark.skipif(os.getenv("DOSIMETRY_TEST_EGS") != "1", reason="requires egs_app")


@pytest.mark.parametrize(
    "g,c", [(0, 0), (90, 0), (0, 90), (450, -90), (-20, 23.1), (37, 24), (135, 90)]
)
def test_beam_to_room_and_engine_angles(g, c):
    R = rotation(g, c)
    np.testing.assert_allclose(R.T @ R, np.eye(3), atol=1e-13)
    assert np.linalg.det(R) == pytest.approx(1)
    np.testing.assert_allclose(
        R @ [0, 0, -1000],
        [1000 * math.sin(math.radians(g)), 0, -1000 * math.cos(math.radians(g))],
        atol=1e-10,
    )
    spec = Spec(start=0, sweep=0, collimator=c, amplitude=0)
    _, m = model(spec, 0)
    deck = render(m, "open", 1000, [110, 130], gantry=g)
    assert "inscribed geometries = water " in deck
    angles = re.findall(r"rotation = (.+)", deck)
    if g == c == 0:
        assert not angles
        return
    # Independent reconstruction of EGSnrc's passive Y and Z matrices.
    _, b, d = map(float, angles[1 if g else 0].split())
    y = np.array([[math.cos(b), 0, -math.sin(b)], [0, 1, 0], [math.sin(b), 0, math.cos(b)]])
    z = np.array([[math.cos(d), math.sin(d), 0], [-math.sin(d), math.cos(d), 0], [0, 0, 1]])
    np.testing.assert_allclose(y @ z, R, atol=1e-13)
    if g:
        assert "egs_transformed_source" in deck and angles[0] == angles[-1]
    if g == 90:
        np.testing.assert_allclose(R @ [1, 0, 0], [0, 0, 1], atol=1e-14)
    if g == 0 and c == 90:
        np.testing.assert_allclose(R @ [1, 0, 0], [0, 1, 0], atol=1e-14)


@pytest.mark.parametrize(
    "bad",
    [
        dict(steps=25),
        dict(steps=0),
        dict(steps=252),
        dict(histories=101),
        dict(seed=0),
        dict(start=float("nan")),
        dict(field="patient"),
        dict(collimator=351, amplitude=20),
        dict(sweep=361),
    ],
)
def test_configuration_bounds(bad):
    with pytest.raises(ValueError):
        Spec(**bad)


def test_warning_without_warning_prefix():
    with pytest.raises(ValueError, match="warning"):
        check_log(
            "getTransformation: the rotation specified by\n0 1 1\n is not a rotation\n",
            "open",
            100,
            [1, 2],
            1000,
        )


def test_room_grid_and_legacy_grid():
    m = default_model()
    assert grid_mm(m)[2][0] == 0
    _, m = model(Spec(), 0.5)
    for e in grid_mm(m, centered=True):
        np.testing.assert_array_equal(e, np.arange(-102.5, 103.0, 5.0))
    m["water"]["ssd_mm"] = 900
    with pytest.raises(ValueError, match="centred"):
        render(m, "open", 1000, [1, 2], gantry=15)


def test_every_sampling_rate_preserves_control_points():
    for n in range(12, 241, 12):
        spec = Spec(steps=n)
        jobs = schedule(spec)
        assert len(jobs) == 11 * n // 12 == len({tuple(j["ranmar"]) for j in jobs})
        assert sum(j["weight"] for j in jobs) == pytest.approx(1.0)
        points = set(frames(spec))
        assert all(Fraction(i, 2 * n) in points for i in range(2 * n + 1))
        assert all(j["t1"] <= 8 or j["t0"] >= 10 for j in jobs)
        assert all(a["mu1"] == b["mu0"] for a, b in zip(jobs, jobs[1:]))
        assert jobs[0]["mu0"] == 0 and jobs[-1]["mu1"] == 200
    assert pose(Spec(), Fraction(1, 4))[0] == 360
    assert pose(Spec(start=0, sweep=-300), 1)[0] == -300
    assert pose(Spec(), Fraction(1, 3))[3] != pose(Spec(), Fraction(5, 12))[3]


def test_preview_and_tamper(tmp_path):
    d = tmp_path / "arc preview"
    spec = Spec(steps=12, field="offset", start=25, sweep=-235)
    meta = execute(d, spec, workers=2)
    assert meta == verify_arc(d) and meta["mode"] == "geometry" and not (d / "layers.f32").exists()
    assert not (d / "step-004").exists()
    with pytest.raises(FileExistsError):
        execute(d, spec)
    file = d / "step-000" / "model.egsinp"
    assert file.read_text() == job_input(spec, meta["jobs"][0])[1]
    file.write_text("changed")
    with pytest.raises(ValueError, match="preview"):
        verify_arc(d)


def test_every_native_midpoint_is_in_playback():
    meta = verify_arc(DEMO, display_only=True)
    spec = Spec(**meta["spec"])
    with (DEMO / "delivery.csv").open() as stream:
        seq = {float(row["time_s"]): row for row in csv.DictReader(stream)}
    assert len(seq) == 673
    assert seq[8]["beam_on"] == "0" and seq[10]["beam_on"] == "1"
    assert seq[8]["a20"] != seq[10]["a20"]
    for job in meta["jobs"]:
        t = (job["t0"] + job["t1"]) / 2
        row = seq[t]
        m, _ = job_input(spec, job)
        tips = m["fields"]["open"]["tips_mm"]
        assert float(row["gantry_deg"]) == pytest.approx(job["gantry_deg"])
        assert float(row["collimator_deg"]) == pytest.approx(job["collimator_deg"])
        assert float(row["mu"]) == pytest.approx((job["mu0"] + job["mu1"]) / 2)
        for i, (a, b) in enumerate(tips):
            assert [float(row[f"a{i}"]), float(row[f"b{i}"])] == [a, b]


def test_display_freeze_scrub_and_scale():
    meta = verify_arc(DEMO, display_only=True)
    layers = read_layers(DEMO, meta)
    jobs = meta["jobs"]

    def at(t):
        return accumulate(layers, jobs, mu(Fraction(t, 24)))

    assert at(24).max() == pytest.approx(1.0, abs=1e-7)
    assert not at(0).any()
    assert np.array_equal(at(8), at(9)) and np.array_equal(at(8), at(10))
    assert np.array_equal(at(8), layers[:16].sum(axis=0, dtype=float))
    assert (at(11) >= at(8)).all() and (at(11) > at(8)).any()
    np.testing.assert_array_equal(accumulate(layers, jobs, 1.5), layers[0].astype(float) / 2)
    with pytest.raises(ValueError):
        accumulate(layers, jobs, 201)


def test_display_rejects_tampering(tmp_path):
    def save(meta):
        (tmp_path / "arc.json").write_text(json.dumps(meta))

    original = json.loads((DEMO / "arc.json").read_text())
    save(dict(original, clinical_use=True))
    with pytest.raises(ValueError):
        verify_arc(tmp_path, display_only=True)
    meta = json.loads((DEMO / "arc.json").read_text())
    meta["jobs"][1]["mu1"] += 1
    save(meta)
    with pytest.raises(ValueError, match="schedule"):
        verify_arc(tmp_path, display_only=True)
    save(original)
    for name in ("machine.xml", "delivery.csv"):
        shutil.copyfile(DEMO / name, tmp_path / name)
    (tmp_path / "layers.f32").write_bytes(b"partial")
    with pytest.raises(ValueError, match="layer"):
        verify_arc(tmp_path, display_only=True)
    (tmp_path / "delivery.csv").write_text("wrong")
    with pytest.raises(ValueError, match="delivery"):
        verify_arc(tmp_path, display_only=True)


@native
def test_native_arc_resume_and_sum(tmp_path):
    out = tmp_path / "water"
    spec = Spec(steps=12, histories=3000, start=19, sweep=-300)
    meta = execute(out, spec, run=True, workers=2)
    assert verify_arc(out) == meta
    g = read_3ddose(out / "combined.3ddose")
    layers = read_layers(out, meta)
    np.testing.assert_allclose(layers.sum(axis=0, dtype=float), g.dose / g.dose.max(), atol=1e-7)
    paths = sorted(out.glob("step-*"))
    raw = [read_3ddose(p / "synthetic_open.3ddose") for p in paths]
    weights = np.array([12, 14, 21, 24, 16, 21, 23, 15, 18, 22, 14]) / 200
    np.testing.assert_allclose(
        g.dose, np.average([v.dose for v in raw], axis=0, weights=weights), atol=1e-25
    )
    unc = np.sqrt(sum((w * v.dose * v.rel_unc) ** 2 for v, w in zip(raw, weights)))
    np.testing.assert_allclose(g.dose * g.rel_unc, unc, atol=1e-25)
    # A partial run can be resumed using its saved design and a different worker count.
    (out / "arc.json").unlink()
    shutil.rmtree(paths[0])
    before = (paths[1] / "run.json").read_bytes()
    with pytest.raises(ValueError, match="Resume"):
        execute(out, Spec(seed=7), run=True, resume=True)
    execute(out, run=True, resume=True)
    assert (paths[1] / "run.json").read_bytes() == before and verify_arc(out) == meta
    with (paths[0] / "engine.log").open("a") as f:
        f.write("\n is not a rotation\n")
    with pytest.raises(ValueError, match="warning"):
        verify_arc(out)


@native
def test_native_offset_rotation(tmp_path):
    app, _ = executable()
    for g, c in [(0, 0), (90, 0), (180, 0), (270, 0), (0, 90)]:
        m = default_model()
        m["water"].update(nxy=41, nz=41)
        m["fields"]["offset"]["collimator_deg"] = c
        path = tmp_path / f"g{g}c{c}"
        path.mkdir()
        seeds = [7060, 14710]
        (path / "model.egsinp").write_text(render(m, "offset", 60000, seeds, gantry=g))
        run_field(
            m, tmp_path, "offset", 60000, seeds[0], app, folder=path, seed_pair=seeds, gantry=g
        )
        grid, _ = read_case(m, tmp_path, "offset", folder=path, gantry=g)
        centroid = np.array(
            [
                10 * np.average(x, weights=grid.dose.sum(axis=ax))
                for x, ax in zip(grid.centers, [(0, 1), (0, 2), (1, 2)])
            ]
        )
        if g == c == 0:
            baseline = centroid
            assert baseline[0] > 14 and baseline[1] < -5
        np.testing.assert_allclose(centroid, rotation(g, c) @ baseline, atol=4)
