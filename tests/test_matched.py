"""Tests for native matched geometry, history accumulation and replay."""

import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from textwrap import indent

import numpy as np
import pytest

from dosimetry.beam.a19 import insert
from dosimetry.beam.matched import NAMES, PAIRS, RATIOS, Study, render
from dosimetry.beam.matched_analysis import analyze
from dosimetry.beam.matched_run import check_job, directory, execute, prepare, restore
from dosimetry.beam.matched_stats import (
    NORM,
    Moments,
    check_transport,
    evaluate,
    read_job,
    read_state,
)

native = pytest.mark.skipif(
    os.getenv("DOSIMETRY_TEST_CHAMBER") != "1",
    reason="requires EGSnrc with egs_chamber and g++",
)


def test_deck():
    s = Study(histories=10000, repeats=2, seed=311, xcse=16, cube_mm=2, energy_mev=1.25)
    a, b = render(s), render(s, 1)
    assert a.replace("311 9373", "312 9373") == b
    assert a.count(":start calculation geometry:") == 4
    assert a.count(":start source definition:") == 1
    assert "TmpPhsp = 1" in a and "energy = 1.25" in a
    assert "subgeometries = water_ref water_mask a19_gas" in a
    assert "subgeom regions = 3" in a
    assert a.count("correlated geometries =") == 3
    assert a.count("enhance regions = -2") == 4
    assert a.count("enhancement = 16") == 4
    assert "rejection = 16" in a
    assert "cavity mass = 0.008" in a
    assert s.masses() == pytest.approx((0.008, 0.62, 0.0007469697814))
    assert "set label = virtual_mask 3 6 9 12 16 19 22 25" in a
    assert "set label = gas_mask 3 6 9 12 16 19 22 25" in a
    virtual = a.split("name = virtual\n")[1].split(":stop geometry:")[0]
    assert "c552" not in virtual and "air" not in virtual
    assert "range rejection" not in render(Study(xcse=1))


@pytest.mark.parametrize(
    "parameter",
    [
        {"cube_mm": 0},
        {"cube_mm": 7},
        {"energy_mev": float("nan")},
        {"energy_mev": 100},
        {"seed": 31327, "repeats": 2},
        {"seed": 0},
        {"xcse": 0},
        {"xcse": 513},
        {"xcse": True},
        {"histories": 12001},
        {"histories": 0},
        {"repeats": 0},
    ],
)
def test_limits(parameter):
    with pytest.raises(ValueError):
        Study(**parameter)


def test_staging(tmp_path):
    study = Study(repeats=2)
    out = tmp_path / "with spaces"
    prepare(study, out)
    assert restore(out) == study
    with pytest.raises(FileExistsError):
        prepare(study, out)
    with pytest.raises(ValueError, match="mix"):
        execute(Study(), out, 2)
    with pytest.raises(ValueError, match="workers"):
        execute(study, out, 0)
    with pytest.raises(FileNotFoundError):
        analyze(out)
    folder = directory(out, 0)
    (folder / "model.egsinp").write_text(render(study, 1))
    with pytest.raises(ValueError, match="Changed input"):
        check_job(study, 0, folder)


def moments(histories):
    return Moments(len(histories), histories.sum(axis=0), histories.T @ histories)


def test_propagated_covariance_against_direct_history_jacobian():
    x = np.array(
        [[4.0, 6, 4], [1, 0, 2], [2, 4, 2], [0, 2, 1], [3, 4, 6], [4, 2, 2], [0, 0, 0]]
    )
    masses = np.array([0.5, 0.8, 0.006])
    a = moments(x[:3]) + moments(x[3:])
    r = evaluate(a, masses)
    # Independent computation with explicit individual history data.
    y = x * NORM / masses
    means = y.mean(axis=0)
    cov = np.cov(y, rowvar=False, ddof=1) / len(x)
    jac = np.zeros((3, 3))
    for k, (i, j) in enumerate(PAIRS):
        jac[k, i] = 1 / means[j]
        jac[k, j] = -means[i] / means[j] ** 2
    np.testing.assert_allclose(r["score_covariance"], cov, atol=1e-26)
    np.testing.assert_allclose(
        r["ratio_covariance"], jac @ cov @ jac.T, rtol=1e-12, atol=1e-18
    )
    for k, name in enumerate(RATIOS):
        i, j = PAIRS[k]
        assert r["ratios"][name]["ratio"] == pytest.approx(means[i] / means[j])
        assert r["ratios"][name]["u"] == pytest.approx(np.sqrt(jac[k] @ cov @ jac[k]))
    assert r["u_product"] == pytest.approx(r["ratios"]["ref_over_gas"]["u"])
    assert (
        r["ratios"]["ref_over_mask"]["u"]
        < r["ratios"]["ref_over_mask"]["u_if_covariance_ignored"]
    )


def test_negative_covariance():
    a = moments(np.array([[1.0, 3, 1], [2, 2, 3], [3, 1, 2], [2, 2, 1]]))
    r = evaluate(a, [1, 1, 1])["ratios"]["ref_over_mask"]
    assert r["score_correlation"] == pytest.approx(-1)
    assert r["u"] > r["u_if_covariance_ignored"]


def test_bad_moments():
    with pytest.raises(ValueError, match="Missing dose"):
        evaluate(moments(np.zeros((4, 3))), [1, 1, 1])
    with pytest.raises(ValueError, match="cross products"):
        evaluate(
            Moments(100, np.ones(3), np.array([[1, 2, 1], [2, 1, 1], [1, 1, 1]])),
            [1, 1, 1],
        )


def test_native_state_shape_and_history_wrap():
    data = """unrelated header
4  34464
 0 100000 0 1
0 0 0
34460  2 4
34464  5 9
34462  3 5
1 2 3
"""
    m, last = read_state(data, 100000)
    assert last.tolist() == [False, True, False]
    assert m.sums.tolist() == [2, 5, 3]
    assert m.products.tolist() == [[4, 1, 3], [1, 9, 2], [3, 2, 5]]
    for wrong in (
        data.replace("0 100000", "0 99999"),
        data.replace("0 0 0", "0 1 1"),
        data.replace("1 2 3", "1 nan 3"),
        data.replace("34462", "34465"),
        data.replace("5 9", "5 -1"),
        data.split("1 2 3")[0],
        data + "0\n",
    ):
        with pytest.raises(ValueError):
            read_state(wrong, 100000)


@native
def test_native_geometry(tmp_path):
    house = Path(os.environ["HEN_HOUSE"])
    config = Path(os.environ["EGS_CONFIG"]).read_text()
    machine = re.search(r"(?m)^\s*my_machine\s*=\s*([\w.+-]+)", config)[1]
    lib = house / "egs++/dso" / machine
    src = Path(__file__).with_name("a19_matched.cpp")
    exe = tmp_path / "check"
    subprocess.run(
        [
            "g++",
            "-O2",
            "-std=c++17",
            src,
            "-I" + str(house / "egs++"),
            "-I" + str(house / "lib" / machine),
            "-L" + str(lib),
            "-Wl,-rpath," + str(lib),
            "-legspp",
            "-o",
            exe,
        ],
        check=True,
    )
    deck = tmp_path / "geometry.egsinp"
    deck.write_text(render(Study()))
    subprocess.run([exe, deck], check=True)


@native
def test_identical_media_replay(tmp_path):
    # Replace the physical insert with its water twin. Full RNG replay makes
    # both the history sums and cross product agree event for event.
    study = Study(histories=50000, xcse=16, seed=9143)
    phys, wet = [
        indent(insert("chamber", "gas_mask", virtual=v)[0], "    ")
        for v in (False, True)
    ]
    deck = (
        render(study)
        .replace(phys, wet)
        .replace(f"cavity mass = {study.masses()[2]:.14g}", "cavity mass = 0.62")
    )
    work = tmp_path / "egs_chamber"
    work.mkdir()
    (work / "same.egsinp").write_text(deck)
    result = subprocess.run(
        [shutil.which("egs_chamber"), "-i", "same"],
        cwd=work,
        env=dict(os.environ, EGS_HOME=str(tmp_path) + os.sep),
        capture_output=True,
        text=True,
        check=True,
    )
    assert re.search(r"mask_over_gas\s+1\.00000", result.stdout)
    m, _ = read_state((work / "same.egsdat").read_text(), study.histories)
    assert m.sums[1] == m.sums[2] > 0
    np.testing.assert_array_equal(m.products[1], m.products[2])


@native
@pytest.mark.parametrize("factor", [1, 64])
def test_transport_and_reanalysis(tmp_path, factor):
    out = tmp_path / "matched water"
    study = Study(histories=100000, repeats=2, seed=3111, xcse=factor)
    prepare(study, out)
    execute(study, out, 2)
    d = directory(out, 0)
    first = (d / "completed.json").read_bytes()
    (directory(out, 1) / "completed.json").unlink()
    execute(study, out, 1)
    assert (d / "completed.json").read_bytes() == first
    report = analyze(out)
    assert report["histories"] == 200000
    assert json.loads((out / "summary.json").read_text())["score_order"] == list(NAMES)
    for name in ("comparison", "convergence"):
        assert (out / (name + ".png")).read_bytes()[:4] == b"\x89PNG"
    log = (d / "engine.log").read_text()
    for bad in [
        log.replace("last case = 100000", "last case = 50"),
        log.replace("(regions: 3)", "(regions: 4)"),
        log.replace("enhancement = On", "enhancement = Off"),
        log.replace("finishSimulation(egs_chamber) 0", ""),
        log + "\nFatal error\n",
        log.replace("3111 9373", "91 92"),
    ]:
        with pytest.raises(ValueError):
            check_transport(bad, study, 0)
    (d / "engine.log").write_text(log.replace("ref_over_mask", "missing"))
    with pytest.raises(ValueError, match="ambiguous"):
        read_job(d, study, 0)
    with pytest.raises(ValueError, match="file mismatch"):
        analyze(out)
