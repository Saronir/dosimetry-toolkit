"""Fixed-budget quadrature tests and a small opt-in four-arm EGSnrc study."""

import json
import os
from unittest.mock import patch

import numpy as np
import pytest

from dosimetry.head.motion import exposure, samples
from dosimetry.head.sampling import (
    ALL,
    METHODS,
    PATTERN_NAMES,
    Design,
    Opening,
    allocate,
    delivery,
    sample,
)
from dosimetry.head.sampling_analysis import contrast, geometry_tables
from dosimetry.head.sampling_cli import process
from dosimetry.head.sampling_io import start, verify_plan
from dosimetry.head.study_analysis import _gap_integral


def metric(d, points):
    return Opening(d).error(
        np.array([s["mu"] for s in points]), np.array([s["delta_mu"] for s in points])
    )


@pytest.mark.parametrize("n", [2, 12, 24, 25, 48])
@pytest.mark.parametrize("g", [4.8, 5.0, 9.97, 20.0])
def test_sweep_agrees_with_existing_interval_integral(g, n):
    d = delivery("sweep", g)
    p = sample(d, "uniform", n, 9)
    mse, peak, _ = _gap_integral(n, g, np.arange(-199, 200, 2))
    np.testing.assert_allclose(metric(d, p), [np.sqrt(mse), peak], atol=1e-9)
    np.testing.assert_allclose([q["mu"] for q in p], [q["mu"] for q in samples(d, n)])


def test_adaptive_avoids_aliasing_and_keeps_exact_uniform():
    d = delivery("bands")
    coarse = sample(d, "uniform", 25, 2)
    better = sample(d, "adaptive", 25, 2)
    assert len(better) == len(coarse)
    assert metric(d, coarse)[0] == pytest.approx(1.44149922)
    assert metric(d, better)[0] < 0.3
    assert sample(d, "uniform", 24, 2) == sample(d, "adaptive", 24, 3)
    assert metric(d, sample(d, "adaptive", 24, 3))[0] < 1e-10
    assert metric(delivery("picket"), sample(delivery("picket"), "adaptive", 10, 8))[0] < 1e-10


@pytest.mark.parametrize("pattern", PATTERN_NAMES)
def test_mu_partition_and_holds(pattern):
    d = delivery(pattern)
    for m in ALL:
        pts = sample(d, m, 17, 12345)
        mu = np.array([p["mu"] for p in pts])
        assert np.all(np.diff(mu) > 0)
        assert sum(p["delta_mu"] for p in pts) == pytest.approx(d.mu[-1])
        assert sum(p["weight"] for p in pts) == pytest.approx(1.0)
        for p in pts:
            i = p["interval"]
            assert d.mu[i] <= p["mu"] < d.mu[i + 1]
            assert 0 <= p["fraction"] < 1
            assert np.interp(p["time_s"], d.time, d.mu) == pytest.approx(p["mu"])
        if m == "adaptive":
            widths = np.array([p["delta_mu"] for p in pts])
            np.testing.assert_allclose(mu, np.cumsum(widths) - widths / 2)
            assert metric(d, pts)[0] <= metric(d, sample(d, "uniform", 17, 0))[0] + 1e-9
        if m in ("stratified", "reference"):
            np.testing.assert_array_equal((mu / d.mu[-1] * 17).astype(int), np.arange(17))
        if m in ("random", "stratified", "reference"):
            assert pts == sample(d, m, 17, 12345)
            assert pts != sample(d, m, 17, 12346)
            if m == "random":
                assert len(set((mu / d.mu[-1] * 17).astype(int))) < 17


def test_adaptive_responds_to_speed_and_gap_changes():
    d = delivery("modulated")
    p = sample(d, "adaptive", 25, 0)
    assert np.ptp([v["weight"] for v in p]) > 0.01
    assert metric(d, p)[0] < metric(d, sample(d, "uniform", 25, 0))[0]
    # An independent fine-grid calculation exercises leaf motion, stationary
    # tips, clipping and an interior hold. Spatial resolution limits agreement.
    x = np.arange(-49.9995, 50, 0.001)
    y = [-37.5, -12.5, 12.5, 37.5]
    diff = exposure(d, x, y, p) - exposure(d, x, y)
    assert np.sqrt(np.mean(diff**2)) == pytest.approx(metric(d, p)[0], abs=0.003)


@pytest.mark.parametrize("pattern", PATTERN_NAMES)
def test_binned_profile_integral_matches_fine_grid(pattern):
    d = delivery(pattern)
    pts = sample(d, "stratified", 17, 987)
    local, binned = Opening(d).profile_error(pts)
    assert binned <= local + 1e-10
    x = np.arange(-42.4995, 42.5, 0.001)
    y = [-37.5, -12.5, 12.5, 37.5]
    err = exposure(d, x, y, pts) - exposure(d, x, y)
    assert np.sqrt(np.mean(err**2)) == pytest.approx(local, abs=0.005)
    smooth = err.reshape(4, 17, -1).mean(axis=2)
    assert np.sqrt(np.mean(smooth**2)) == pytest.approx(binned, abs=0.005)


def test_fair_counts_reproducible_streams_and_independent_halves():
    design = Design(budget=10100, repeats=3, states=11, reference_states=41)
    meta = design.plan()
    assert meta == design.plan()
    assert meta["comparison_histories"] == 4 * 3 * 10100
    assert meta["reference_histories"] == 4 * 3 * 10100
    streams = set()
    for c in meta["cases"]:
        ref = c["method"] == "reference"
        assert c["histories"] == sum(j["histories"] for j in c["jobs"]) == 10100 * (4 if ref else 1)
        assert c["states"] == (41 if ref else 11)
        assert c["parts"] == (1 if ref else 2)
        for part in range(1, c["parts"] + 1):
            pts = [j for j in c["jobs"] if j["part"] == part]
            assert len(pts) == c["states"]
            assert sum(j["weight"] for j in pts) == pytest.approx(1)
            assert all(j["histories"] >= 10 and j["histories"] % 10 == 0 for j in pts)
            for i, j in enumerate(pts):
                assert all(
                    j[k] == c["jobs"][i][k] for k in ("mu", "histories", "weight", "fraction")
                )
                streams.add(tuple(j["ranmar"]))
    assert len(streams) == meta["scores"]
    assert sum(r["histories"] for r in geometry_tables(meta)["samples"]) == 3 * 10100 * 8


def test_history_apportionment():
    assert allocate([0.899, 0.1, 0.001], 30) == [10, 10, 10]
    assert allocate([0.15, 0.55, 0.30], 10000) == [1500, 5500, 3000]
    for w, b in [([0.3, 0.4], 100), ([0.5, 0.5], 10), ([0, 1], 100), ([np.nan], 100), ([1], 21)]:
        with pytest.raises(ValueError):
            allocate(w, b)


@pytest.mark.parametrize(
    "config",
    [
        {"budget": 1001},
        {"budget": 20},
        {"states": 1},
        {"gap_mm": 7},
        {"pattern": "sweep", "gap_mm": 0},
        {"reference_states": 25},
        {"reference_factor": 0},
        {"seed": 31327},
        {"repeats": 1},
        {"pattern": "x"},
        {"budget": 600, "reference_states": 400},
    ],
)
def test_bad_design(config):
    with pytest.raises(ValueError):
        Design(**config).plan()


def test_nested_variance_and_reference_uncertainty():
    ref = np.array([[9.0], [11.0]])
    methods = np.array([[8.0], [12.0]])
    diff = np.array([[-1.0], [1.0]])
    v = contrast(methods, diff, ref, stochastic=True)
    assert v["delivery_rmse_pct"] == pytest.approx(20)
    assert v["mean_difference_pct"] == 0
    assert v["reference_se_pct"] == pytest.approx(10)
    assert v["combined_se_pct"] == pytest.approx(10 * np.sqrt(5))
    assert v["transport_sd_pct"] == pytest.approx(10)
    assert v["schedule_var_pct2"] == pytest.approx(700)
    assert contrast(ref, diff, ref, stochastic=False)["schedule_sd_pct"] == 0.0
    assert contrast(ref, diff * 3, ref, stochastic=True)["schedule_sd_pct"] is None


def test_offline_preview_and_tamper_checks(tmp_path):
    folder = tmp_path / "study with spaces"
    design = Design(pattern="modulated", states=8, repeats=2)
    with patch("dosimetry.head.sampling_io.engine_id", side_effect=AssertionError):
        plan = start(folder, design)
        process(folder, plan)
        assert (folder / "geometry.png").read_bytes().startswith(b"\x89PNG")
        assert not (folder / "comparison.csv").exists()
        process(folder, verify_plan(folder), check=True, plots=False)
    with pytest.raises(ValueError, match="exists"):
        start(folder, design)
    with (folder / "samples.csv").open("a") as out:
        out.write("changed")
    with pytest.raises(ValueError, match="Changed"):
        process(folder, plan, check=True, plots=False)
    plan["cases"][0]["jobs"][0]["weight"] += 0.1
    (folder / "plan.json").write_text(json.dumps(plan))
    with pytest.raises(ValueError, match="weight"):
        verify_plan(folder)


@pytest.mark.skipif(os.getenv("DOSIMETRY_TEST_EGS") != "1", reason="requires native egs_app")
def test_four_methods_native_resume_and_verification(tmp_path):
    folder = tmp_path / "small study"
    design = Design(
        pattern="sweep",
        gap_mm=9.8,
        states=3,
        budget=60000,
        repeats=2,
        reference_states=6,
        reference_factor=2,
    )
    start(folder, design)
    plan = start(folder, design, resume=True, run=True)
    tables = process(folder, plan, run=True, workers=3)
    assert [r["method"] for r in tables["comparison"]] == list(METHODS)
    assert all(r["total_histories"] == 120000 for r in tables["comparison"])
    for name in ("geometry", "comparison", "profiles", "water"):
        assert (folder / f"{name}.png").read_bytes().startswith(b"\x89PNG")
    with patch("dosimetry.head.sampling_io.run_series", side_effect=AssertionError):
        process(folder, verify_plan(folder), check=True, run=True, plots=False)
        new = start(folder, design, resume=True, run=True)
        assert process(folder, new, run=True, plots=False) == tables
        with pytest.raises(ValueError, match="sampling plan"):
            start(folder, Design(), resume=True, run=True)
    bad = folder / "runs/uniform-r01/part_1_state_0000/engine.log"
    bad.write_text(bad.read_text().replace("last case = 10000", "last case = 9999"))
    with pytest.raises(ValueError, match="history|metadata"):
        process(folder, plan, check=True, run=True, plots=False)
