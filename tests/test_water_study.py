"""Generated input only, including the optional native transport checks."""

import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pytest
import test_truebeam

from dosimetry.beam import truebeam as tb
from dosimetry.beam import water_run as run
from dosimetry.beam.collimation import Field
from dosimetry.beam.matched_run import manifest
from dosimetry.beam.water import from_source, prepare, restore
from dosimetry.beam.water_analysis import analyze, compare, options
from dosimetry.beam.water_field import (
    CENTERS,
    clearance,
    dimensions,
    occlusion,
    origins,
    radius,
    screens,
    visible,
)
from dosimetry.beam.water_scores import (
    Curve,
    Extract,
    active_volume,
    centers,
    current_scores,
    ratio,
    window,
)
from dosimetry.dose import read_3ddose
from dosimetry.head.deck import block
from dosimetry.head.transport import digest, write_json

pair = test_truebeam.pair
DEMO = Path(__file__).resolve().parents[1] / "simulations/beam"


def test_stage_and_inherit_a19_field(pair, tmp_path):
    field = Field((-5, 6, -17, 19), ((-3, 4),) * 60)
    w = from_source(pair, records=1000, repeats=3, field=field, offset=101)
    doc = manifest(w.study)
    doc["schema"] = "dosimetry.a19_result.iaea.v1"
    doc["settings"]["xcse"] = 64
    doc["settings"]["beam"]["path"] = "/old/file.IAEAphsp"
    f = tmp_path / "a19.json"
    write_json(f, doc)
    w2 = from_source(pair, records=1000, repeats=3, match=f)
    assert w2.study == w.study and w2.match_hash == digest(f)
    assert w2.study.interval(2) == (2101, 3101)
    assert w2.shape == (150, 151, 151)
    for obj in field.geometry():
        assert obj in w2.render(0).replace("\n    ", "\n")
    assert "iaea_phsp_source" in w2.render(0)
    prepare(w2, tmp_path / "water")
    assert restore(tmp_path / "water") == w2
    with pytest.raises(ValueError, match="override"):
        from_source(pair, records=1000, field=Field(), match=f)
    doc["settings"]["beam"]["sha256"] = "1" * 64
    write_json(f, doc)
    with pytest.raises(ValueError, match="differs"):
        from_source(pair, records=1000, match=f)
    doc["source"]["ssd_cm"] = 90
    write_json(f, doc)
    with pytest.raises(ValueError, match="Incompatible"):
        from_source(pair, records=1000, match=f)


def test_detector_and_separable_curves(pair):
    w = from_source(pair, records=1000, repeats=3, pitch=3, dz=3)
    x, z = centers(w.xy), centers(w.depth)
    a = z[:, None, None] + x[None, None, :] * 0.2 + x[None, :, None] * 0.1 + 50
    e = Extract(w, [100.5, 190.5], 9, 9)
    o = e(a)
    np.testing.assert_allclose(o["pdd", 0], z + 50)
    np.testing.assert_allclose(o["profile_x", 100.5], 150.5 + x * 0.2)
    np.testing.assert_allclose(o["profile_y", 190.5], 240.5 + x * 0.1)
    idx, wt = active_volume(w, 100.5)
    assert np.isclose(wt.sum(), 1) and idx.size > 10
    np.testing.assert_allclose(e(np.ones(w.shape))["mask", 100.5], [1, 1])
    np.testing.assert_allclose(o["mask", 100.5], [150.5, 150.5], atol=0.03)
    with pytest.raises(ValueError, match="outside"):
        window(w.depth, 2, 8)
    with pytest.raises(ValueError, match="boundary"):
        options(w, [1])
    with pytest.raises(ValueError, match="disjoint"):
        from_source(pair, records=1000, repeats=1)


def test_correlated_normalization_and_no_extrapolation():
    x = np.arange(5.0)
    jobs = np.arange(1.0, 6.0)[:, None] * np.array([1.0, 3.0, 4.0, 2.0, 1.0])
    c = Curve(x, jobs, 2)
    y, u = c.values()
    np.testing.assert_allclose(y, [25, 75, 100, 50, 25])
    assert np.max(u) == 0
    assert ratio(np.zeros(5), np.zeros(5)) == (None, None)
    key = ("pdd", 0)
    rows, s = compare(
        {key: c}, {key: (np.array([0.5, 2, 5]), np.array([49.0, 100, 45]))}
    )
    assert rows[0]["delta_pp"] == pytest.approx(1)
    assert rows[-1]["status"] == "outside_voxel_centers"
    assert s[0]["skipped"] == 1 and s[0]["compared"] == 2
    with pytest.raises(ValueError, match="outside"):
        c.values([5])


def test_edge_metrics_and_small_field_conditions():
    x = np.arange(-90, 91.0)
    y = 100 * np.clip((60 - np.abs(x)) / 20, 0, 1)
    dim = dimensions(x, y)
    assert dim["left_50_mm"] == -50 and dim["right_50_mm"] == 50
    assert dim["fwhm_mm"] == 100 and dim["right_80_20_mm"] == 12
    assert clearance(Field(), 100, (0, 0, 0, 0)) == pytest.approx(55)
    assert radius()[0] == 12 and radius(0.67)[0] == pytest.approx(12.2523)
    assert radius(dd10x=67)[0] == pytest.approx(11.1199)
    with pytest.raises(ValueError):
        radius(0.67, 67)
    small = Field((-4, 4, -4, 4))
    assert screens(small, 100, {}, 12, 4, 2)[0]["screen"] == "geometric_risk"
    dims = {"x": dim, "y": dim}
    result = screens(Field(), 100, dims, 12, 4, 10)
    assert result[-1]["min_profile_clearance_mm"] == pytest.approx(15.06668787)
    assert result[0]["screen"] == "clearance_only"
    assert screens(Field(), 100, {}, 12, 4, 10)[0]["screen"] == "indeterminate"
    # A notch away from both axes can be the closest obstruction.
    tips = list(Field().tips_mm)
    tips[31] = (0, 0)
    assert clearance(Field(tips_mm=tips), 0, (0, 0, 0, 0)) == pytest.approx(2.5)


def test_finite_source_jaws_and_partial_occlusion():
    narrow = Field((-1, 1, -1, 1))
    # At depth 0 this ray passes the distal X face but hits the proximal face.
    assert not visible(narrow, np.array([0.67]), np.array([0.0]), 0, 0, 0)[0]
    assert visible(Field(), np.zeros(1), np.zeros(1), 54.9, 0, 100)[0]
    assert not visible(Field(), np.zeros(1), np.zeros(1), 55.1, 0, 100)[0]
    h = np.zeros((len(CENTERS),) * 2, dtype=int)
    h[60, 60] = 200
    h[80, 60] = 100
    rows, src = occlusion(narrow, h, 300, [100], [0])
    assert src["cax"][0]["classification"] == "partial_in_sample"
    assert rows[0]["blocked_core_2mm"] == pytest.approx(1 / 3)
    rows, src = occlusion(Field(), h, 300, [100], [0, 70])
    assert rows[0]["blocked_core_2mm"] == 0 and rows[1]["blocked_core_2mm"] == 1
    assert (
        occlusion(narrow, h * 0, 0, [100], [0])[1]["cax"][0]["classification"]
        == "insufficient_core"
    )


def test_source_crosses_intermediate_mlc_row():
    # Projected Y moves from +3.0 to -2.24 mm through MLC, both end rows open.
    tips = list(Field().tips_mm)
    tips[30] = (0, 0)
    assert visible(Field(), np.array([0.0]), np.array([20.0]), 0.0, -18.7, 0)[0]
    assert not visible(
        Field(tips_mm=tips), np.array([0.0]), np.array([20.0]), 0.0, -18.7, 0
    )[0]


def test_apparent_origin_uses_rotated_source_and_forward_photons(tmp_path):
    rows = np.zeros(5, tb.DTYPE)
    rows["z"] = 27
    rows["type"] = [1, -1, 1, 2, 1]
    rows["u"] = [0, 0, 1, 0, 0.1]
    rows["x"] = 0.1
    rows["y"] = -0.05
    rows.tofile(tmp_path / "tb6x.IAEAphsp")
    h, n = origins(tmp_path, 5)
    assert n == h.sum() == h[80, 50] == 1


def test_lateral_balance_sparsity_and_sign(pair):
    w = from_source(pair, records=1000, repeats=4)
    side = np.zeros((4, 150, 3, 4, 2, 2))
    side[:, 0, 1, 2, 0] = [5, 10]
    side[:, 0, 1, 2, 1, 0] = [14, 15, 16, 15]
    side[:, 0, 1, 2, 1, 1] = 10
    rows = current_scores(w, side)
    r = next(t for t in rows if t["faces"] == "-y" and t["width_mm"] == 6)
    assert r["net_over_sum"] == 0.5 and r["diagnostic"] == "net_out"
    assert r["in_crossings"] == r["out_crossings"] == 40
    assert rows[0]["net_over_sum"] is None and rows[0]["diagnostic"] == "sparse"


def test_comparator_validation(pair, tmp_path):
    w = from_source(pair, records=1000, repeats=3)
    opts = {"beam_file": DEMO / "synthetic.json", "scans": DEMO / "scans.csv"}
    ds, _, _, m, ref = options(w, [50], **opts)
    assert ds == [50, 100] and m["provenance"] == "synthetic" and len(ref) == 3
    with pytest.raises(ValueError, match="both"):
        options(w, scans=opts["scans"])
    b = json.loads(opts["beam_file"].read_text())
    b["setup"]["ssd_mm"] = 900
    opts["beam_file"] = tmp_path / "bad.json"
    write_json(opts["beam_file"], b)
    with pytest.raises(ValueError, match="Comparator"):
        options(w, **opts)


@pytest.mark.skipif(
    os.getenv("DOSIMETRY_TEST_CHAMBER") != "1",
    reason="needs EGSnrc toolchain and native source",
)
def test_native_water_agrees_with_stock_scorer_and_replays(pair, tmp_path, monkeypatch):
    w = from_source(pair, records=6000, repeats=2, pitch=5, dz=5)
    out = tmp_path / "run"
    prepare(w, out)
    with tempfile.TemporaryDirectory(prefix="water_test_", dir="/tmp") as home:
        base = Path(home)
        app = run.build(base, base / "build.log")
        work = base / "egs_app"
        tb.stage(w.study.beam, 1, w.study.histories, work)
        audit = block(
            "ausgab object definition",
            block(
                "ausgab object",
                "name = audit",
                "library = egs_dose_scoring",
                "region dose = no",
                "medium dose = no",
                block(
                    "output dose file", "geometry name = water", "file type = 3ddose"
                ),
            ),
        )
        (work / "model.egsinp").write_text(w.render(0) + audit + "\n")
        with (base / "audit.log").open("wb") as fp:
            subprocess.run(
                [app, "-i", "model"],
                cwd=work,
                env={**os.environ, "EGS_HOME": home + "/"},
                stdout=fp,
                stderr=subprocess.STDOUT,
                check=True,
            )
        run.check_log(base / "audit.log", w, 0)
        reference = read_3ddose(work / "audit.3ddose")
        dose, sides = run.unpack(w, work / "energy.bin")
        np.testing.assert_allclose(reference.dose, dose, rtol=6.0e-6, atol=0)
        assert np.all(sides.sum(axis=(0, 2)) > 0)
        monkeypatch.setattr(run, "build", lambda *_: app)
        run.execute(w, out, 2)
    pair.unlink()
    run.execute(w, out, 1)
    report = analyze(
        out,
        depths=[15, 100],
        beam_file=DEMO / "synthetic.json",
        scans=DEMO / "scans.csv",
        export_grid=True,
    )
    folder = out / "comparison"
    assert report["records"] == 12000
    assert len(list(folder.glob("*.png"))) == 6
    assert (folder / "normalization.png").exists()
    assert len((folder / "profiles.csv").read_text().splitlines()) == 1 + 4 * 61
    grid = read_3ddose(folder / "water.3ddose")
    assert grid.dose.shape == w.shape and grid.z[0] == -10 and grid.z[-1] == 20
    assert (
        digest(folder / "water.3ddose")
        == json.loads((folder / "grid.json").read_text())["sha256"]
    )
    changed = out / "job-001" / "water.npz"
    changed.write_bytes(b"changed")
    with pytest.raises(ValueError, match="Changed water job"):
        run.check_job(w, out, 0)


def test_ambiguous_edges_are_not_a_penumbra():
    x = np.arange(-90, 91.0)
    y = 100 * np.clip((60 - np.abs(x)) / 20, 0, 1)
    y[x == -6] = 70
    dim = dimensions(x, y)
    assert dim["left_80_20_mm"] is None and dim["fwhm_mm"] == 100
    y[x == 8] = 40
    assert dimensions(x, y)["fwhm_mm"] is None


def test_preserve_empty_slices_and_reject_truncation(pair, tmp_path):
    w = from_source(pair, records=1000, repeats=2, pitch=5, dz=5)
    path = tmp_path / "energy.bin"
    np.zeros(np.prod(w.shape) + w.shape[0] * 48).tofile(path)
    dose, sides = run.unpack(w, path)
    assert not dose.any() and not sides.any()
    path.write_bytes(b"bad")
    with pytest.raises(ValueError, match="Incomplete"):
        run.unpack(w, path)


def test_disjoint_comparator_range():
    key = ("pdd", 0)
    c = Curve(np.array([10, 20]), np.array([[2, 1], [1, 3]]), 0)
    rows, metrics = compare({key: c}, {key: (np.array([0, 30]), np.array([100, 50]))})
    assert all(t["status"] == "outside_voxel_centers" for t in rows)
    assert metrics[0]["compared"] == 0 and metrics[0]["rmse_pp"] is None


def test_empty_or_single_job_does_not_imply_zero_uncertainty():
    c = Curve(np.arange(3.0), np.array([[1.0, 0, 0], [2.0, 1, 0], [1.0, 0, 0]]), 0)
    q, u = c.values()
    np.testing.assert_allclose(q, [100, 25, 0])
    assert u[0] == 0 and np.isnan(u[1:]).all()
    key = ("pdd", 0.0)
    rows, summary = compare({key: c}, {key: (c.axis, q)})
    assert summary[0]["compared"] == 1 and rows[2]["status"] == "sparse"
    assert list(c.rows(key))[2]["u_Gy_per_record"] is None
