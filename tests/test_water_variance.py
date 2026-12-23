"""Water sampling tests. The source records are generated, including in native tests."""

from dataclasses import replace

import numpy as np
import pytest
import test_truebeam

from dosimetry.beam import truebeam as tb
from dosimetry.beam.water import from_source, prepare, restore
from dosimetry.beam.water_benchmark import ARMS, check_suite, setup, variants
from dosimetry.beam.water_efficiency import convergence, metric_rows, observe, report
from dosimetry.beam.water_peak import estimate, resampling
from dosimetry.beam.water_run import build, execute, native_stats
from dosimetry.beam.water_scores import Curve, Extract, centers, xy_difference

pair = test_truebeam.pair


@pytest.fixture
def two_parts(pair, monkeypatch):
    other = pair.with_name("part_01.IAEAphsp")
    text = pair.with_suffix(".IAEAheader").read_text()
    other.with_suffix(".IAEAheader").write_text(
        text.replace("701 // test", "700 // test")
    )
    a = np.fromfile(pair, tb.DTYPE)
    a[1:] = a[1:][::-1]
    a.tofile(other)
    monkeypatch.setattr(
        tb, "PUBLISHED", (other.stat().st_size, pair.stat().st_size, 0, 0, 0, 0)
    )
    return [other, pair]


def test_multi_part_pairing(two_parts, tmp_path):
    base = from_source(two_parts, records=2000, repeats=3, split=2, xcse=4)
    assert base.njobs == 6 and base.parts == "01+02"
    expected = [(s.beam.part, s.interval(i)) for s, i in map(base.job, range(6))]
    assert [part for part, _ in expected] == ["01", "02"] * 3
    assert expected[-1][1] == (4001, 6001)
    runs = variants(base, 2, 4)
    assert [r.vr for r in runs.values()] == [(1, 1), (2, 1), (1, 4), (2, 4)]
    seeds = set()
    for w in runs.values():
        assert [
            (s.beam.part, s.interval(i)) for s, i in map(w.job, range(6))
        ] == expected
        seeds.update(w.seeds(i) for i in range(6))
    assert len(seeds) == 24
    out = tmp_path / "bench"
    setup(out, base, 2, 4, True)
    assert check_suite(out)[0] == runs
    assert restore(out / "combined") == runs["combined"]
    assert "part 02 | records [4001,6001)" in runs["combined"].render(5)
    with pytest.raises(ValueError, match="Duplicate"):
        from_source(two_parts * 2, records=2000, repeats=3)
    with pytest.raises(ValueError, match="Not enough"):
        from_source(two_parts, records=60100, repeats=2)
    with pytest.raises(ValueError, match="31327"):
        variants(from_source(two_parts, records=2000, repeats=3, seed=31320), 2, 4)
    with pytest.raises(ValueError, match="exceed"):
        variants(base, 1, 4)
    with pytest.raises(ValueError, match="integer"):
        variants(base, 65, 4)


def test_mismatched_arms_fail(pair, tmp_path):
    w = from_source(pair, records=1000, repeats=2)
    setup(tmp_path / "test", w, 2, 3)
    a = tmp_path / "test" / "analogue" / "study.json"
    (tmp_path / "test" / "split" / "study.json").write_bytes(a.read_bytes())
    with pytest.raises(ValueError, match="Unmatched"):
        check_suite(tmp_path / "test")


def test_variance_log(pair):
    w = from_source(pair, records=1000, repeats=2, split=3, xcse=4)
    line = "Water VR: 3 4 2 1000 40 1080 601 1.803\n"
    assert native_stats(line, w)["paths"] == 1080
    for broken in (
        line * 2,
        line.replace("1080", "1000"),
        line.replace("1.803", "nan"),
        line.replace("3 4", "3 2"),
    ):
        with pytest.raises(ValueError):
            native_stats(broken, w)


def test_common_square_and_pairing(pair):
    w = from_source(pair, records=1000, repeats=2, pitch=5, dz=5)
    x = centers(w.xy)
    dose = np.broadcast_to(100 + x[None, None, :] * 0.1, w.shape)
    scores = Extract(w, [100], 10, 8)(dose)
    assert scores["square", 100] == pytest.approx(100)
    by_job, _, _ = observe(w, dose)
    assert by_job["d100"] == pytest.approx(100)
    assert by_job["x30"] == pytest.approx(103)
    assert by_job["y30"] == pytest.approx(100)
    den = np.array([3.0, 4.0, 5.0, 6.0])
    a = np.array([1.0, 1.0, 2.0, 2.0])
    data = {
        ("profile_x", 100): Curve(
            np.arange(2), np.stack((2 * den, a), 1), 1, square=den
        ),
        ("profile_y", 100): Curve(np.arange(2), np.stack((den, a), 1), 1, square=den),
    }
    _, v, u = xy_difference(data, 100)
    np.testing.assert_allclose(v, [100, 0])
    np.testing.assert_allclose(u, [0, 0])


def test_resampled_peak():
    z = np.arange(1, 300, 2)
    jobs = (
        np.maximum(0, 100 - 0.04 * (z - 17.5) ** 2)[None, :] * np.arange(1, 11)[:, None]
    )
    fit = estimate(z, jobs)
    assert fit.summary["dmax_mm"] == 17.5
    assert fit.summary["u_dmax_mm"] == 0
    assert fit.uncertainty(jobs).max() < 1e-12
    assert estimate(z, jobs * 0) is None
    weights = resampling(10, 2)
    np.testing.assert_allclose(weights[:, ::2].sum(1), 0.5)
    noisy = jobs + np.abs(np.random.default_rng(3).normal(0, 80, jobs.shape))
    peak = estimate(z, noisy)
    assert (
        peak.summary["u_dmax_mm"] > 0
        and peak.summary["sampled_peak_selection_excess_pct"] > 0
    )
    assert peak.summary == estimate(z, noisy).summary
    curve = Curve(z, noisy, 1, peak=peak)
    assert curve.values([100])[1][0] > 0


def test_prefixes_preserve_parts():
    jobs = [
        {"arm": name, "d100": i + 1, "d15": 2 * (i + 1), "records": 1000, "cpu_s": 0.25}
        for name in ARMS
        for i in range(12)
    ]
    rows = convergence(jobs, 3)
    assert {r["jobs"] for r in rows} == {6, 9, 12}
    for r in rows:
        assert r["records"] == 1000 * r["jobs"]
        assert r["cpu_s"] == 0.25 * r["jobs"]
        if r["metric"] == "D100 / D15":
            assert r["estimate"] == 0.5 and r["u"] == 0


def test_fom_pairing_and_degenerate_scores():
    samples = [
        {"d15": n, "d100": n, "d250": 0, "x30": n * 2, "y30": n} for n in range(1, 17)
    ]
    raw = {name: samples for name in ARMS}
    times = dict(zip(ARMS, [1, 2, 4, 8]))
    rows = metric_rows(raw, times, 1)
    for r in rows:
        if r["metric"] == "CAX 100":
            assert r["paired_se_pct"] == 0 and r["delta_pct"] == 0
            assert r["relative_variance_reduction"] == 1
            assert r["cpu_vs_analogue"] == times[r["arm"]]
            assert r["fom_vs_analogue"] == pytest.approx(1 / times[r["arm"]])
            assert r["fom_low_95"] == pytest.approx(r["fom_high_95"])
        if r["metric"] in ("CAX 250", "D100 / D15"):
            assert r["fom"] is None


@test_truebeam.native
def test_native_two_part_benchmark(two_parts, tmp_path):
    import tempfile
    from pathlib import Path

    from dosimetry.beam import water_benchmark as suite

    base = from_source(two_parts, records=2000, repeats=2, pitch=5, dz=5)
    out = tmp_path / "bench"
    setup(out, base, 2, 3, True)
    suite.run_suite(out, 2)
    # Check disabled VRT against the original analogue scorer, same exact seeds.
    one = replace(base, additional=())
    old = tmp_path / "old"
    prepare(one, old)
    with tempfile.TemporaryDirectory(dir="/tmp") as tmp:
        app = build(Path(tmp), Path(tmp) / "log")
        execute(one, old, 2, app=app)
    for i in (0, 1):
        with (
            np.load(old / f"job-{i + 1:03}" / "water.npz") as a,
            np.load(out / "analogue" / f"job-{2 * i + 1:03}" / "water.npz") as b,
        ):
            np.testing.assert_array_equal(a["dose"], b["dose"])
    for path in two_parts:
        path.unlink()
    result = report(out)
    assert result["jobs_per_arm"] == 4 and result["records_per_arm"] == 8000
    assert result["generated_fixture"]
    assert [row["arm"] for row in result["peaks"]] == list(ARMS)
    for name, t in result["timing"].items():
        assert (t["paths"] > t["records"]) == (name in ("split", "combined"))
        assert (t["enhanced_events"] > 0) == (name in ("xcse", "combined"))
    assert len(list((out / "report").glob("*.png"))) == 7
    assert len((out / "report" / "jobs.csv").read_text().splitlines()) == 17
