"""Small, wholly generated IAEA fixtures. Never require redistributing a vendor file."""

import json
import os
import re
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from dosimetry.beam import truebeam as tb
from dosimetry.beam.collimation import EDGES, Field
from dosimetry.beam.matched import Study, render
from dosimetry.beam.matched_analysis import analyze
from dosimetry.beam.matched_run import check_job, directory, execute, prepare, restore
from dosimetry.beam.matched_stats import Moments, check_transport, evaluate, read_job
from dosimetry.head.transport import digest
from dosimetry.phase_space import DTYPE

native = pytest.mark.skipif(
    os.getenv("DOSIMETRY_TEST_CHAMBER") != "1",
    reason="requires EGSnrc with egs_chamber, iaea_phsp_source and g++",
)


@pytest.fixture
def pair(tmp_path, monkeypatch):
    # Substitute a smaller byte count only in these tests.
    n = 120001
    monkeypatch.setattr(tb, "PUBLISHED", (0, 25 * n, 0, 0, 0, 0))
    p = tmp_path / "mixed test.IAEAphsp"
    rows = np.zeros(n, DTYPE)
    rng = np.random.default_rng(601)
    rows["type"] = rng.choice([1, 2, 3], n, p=[0.98, 0.015, 0.005])
    rows["E"] = rng.uniform(0.05, 5, n)
    rows["x"] = rng.uniform(-0.8, 0.8, n)
    rows["y"] = rng.uniform(-0.8, 0.8, n)
    rows["z"] = np.sqrt(27.35**2 - rows["x"] ** 2)
    r = np.sqrt(rows["x"] ** 2 + rows["y"] ** 2 + rows["z"] ** 2)
    rows["u"], rows["v"] = rows["x"] / r, rows["y"] / r
    rows[0] = (5, 0.33, 0, 0, 27, 0, 0)
    for i, q in enumerate((1, -2, 3)):
        rows[i + 1] = (q, 1.5 + i, 1.25, -0.5, 27 + 0.125 * i, 0.1, 0.2)
    rows.tofile(p)
    counts = np.bincount(abs(rows["type"][1:]))[1:]
    counts[0] += 2
    header = {
        "IAEA_INDEX": "701 // test",
        "FILE_TYPE": 0,
        "TITLE": "Test TrueBeam 6MV photon beam, cylindrical fixture",
        "FIELD_SIZE": "above the movable upper jaws",
        "CHECKSUM": n * 25,
        "RECORD_LENGTH": 25,
        "BYTE_ORDER": 1234,
        "RECORD_CONTENTS": "1\n1\n1\n1\n1\n1\n0\n0\n0",
        "RECORD_CONSTANT": "1.0 // weight",
        "PARTICLES": n + 1,
        "ORIG_HISTORIES": tb.PRIMARY,
        "COORDINATE_SYSTEM_DESCRIPTION": "X parallel to the upper jaws",
        **dict(zip(tb.SPECIES, counts)),
    }
    p.with_suffix(".IAEAheader").write_text(
        "".join(f"${k}:\n{v}\n\n" for k, v in header.items())
    )
    return p


def study(p, field=None):
    beam, _ = tb.inspect(p, field=field)
    return Study(beam=beam, energy_mev=None, histories=60000, repeats=2)


def test_layout_and_native_batches(pair, tmp_path, monkeypatch):
    monkeypatch.setattr(tb, "CHUNK", 173)
    beam, scan = tb.inspect(pair.with_suffix(".IAEAheader"))
    assert scan["part"] == "02" and scan["records"] == 120001
    assert scan["reserved_first_type"] == 5 and scan["negative_w_after_first"] == 1
    data = np.fromfile(pair, DTYPE)
    info = tb.stage(beam, 1, 600, tmp_path)
    assert info["start_record"] == 1 and info["stop_record"] == 601
    assert sum(info["counts"].values()) == 600
    raw = tmp_path / "tb6x.IAEAphsp"
    s = np.fromfile(raw, DTYPE)
    assert len(s) == 600 and digest(raw) == info["slice_sha256"]
    assert np.flatnonzero(s["E"] < 0).tolist() == list(range(0, 600, tb.BATCH))
    for col in ("type", "z"):
        np.testing.assert_array_equal(s[col], data[col][1:601])
    np.testing.assert_array_equal(abs(s["E"]), data["E"][1:601])
    for a, b in [("x", "y"), ("u", "v")]:
        np.testing.assert_array_equal(s[a], -data[b][1:601])
        np.testing.assert_array_equal(s[b], data[a][1:601])
    assert digest(pair) == beam.sha256
    assert "$ORIG_HISTORIES:\n600\n" in raw.with_suffix(".IAEAheader").read_text()


@pytest.mark.parametrize(
    "key,value",
    [
        ("RECORD_LENGTH", 29),
        ("PARTICLES", 120001),
        ("BYTE_ORDER", 4321),
        ("ORIG_HISTORIES", 1),
        ("CHECKSUM", 25),
        ("RECORD_CONSTANT", 0.5),
        ("FIELD_SIZE", "below jaws"),
        ("TITLE", "TrueBeam 6MV FFF planar"),
        ("IAEA_INDEX", 705),
        ("RECORD_CONTENTS", "1 1 0 1 1 1 1 0 0"),
    ],
)
def test_header_rejections(pair, key, value):
    p = pair.with_suffix(".IAEAheader")
    p.write_text(re.sub(r"\$" + key + r":\n[^\n]+", f"${key}:\n{value}", p.read_text()))
    with pytest.raises(ValueError):
        tb.inspect(pair)


@pytest.mark.parametrize(
    "key,value",
    [
        ("E", -1),
        ("E", 0),
        ("E", np.nan),
        ("type", 4),
        ("x", np.inf),
        ("z", 29),
        ("u", 1.1),
    ],
)
def test_validate_whole_file_even_beyond_selected_records(pair, key, value):
    r = np.memmap(pair, dtype=DTYPE, mode="r+")
    r[key][-1] = value
    r.flush()
    with pytest.raises(ValueError):
        tb.inspect(pair)


def test_reject_truncated_changed_and_html(pair):
    s = study(pair)
    pair.write_bytes(pair.read_bytes()[:-25])
    with pytest.raises(ValueError, match="bytes"):
        tb.inspect(pair)
    with pytest.raises(ValueError, match="changed"):
        s.beam.verify()
    pair.with_suffix(".IAEAheader").write_text("<html>browser verification</html>")
    with pytest.raises(ValueError, match="browser"):
        tb.inspect(pair)


def test_ranges_and_restore(pair, tmp_path):
    s = study(pair)
    assert s.interval(0) == (1, 60001) and s.interval(1) == (60001, 120001)
    assert s.samples == 600
    for opts in [{"histories": 60010}, {"repeats": 3}, {"energy_mev": 6}]:
        with pytest.raises(ValueError):
            replace(s, **opts)
    with pytest.raises(ValueError):
        replace(s.beam, offset=0)
    out = tmp_path / "test"
    prepare(s, out)
    assert restore(out) == s
    assert (out / "collimation.png").is_file()
    assert not list(out.rglob("*.IAEAphsp"))
    deck = render(s)
    assert "iaea_phsp_source" in deck and "translation = 0 0 -110" in deck
    assert "monoe" not in deck and "primary" not in deck
    assert deck.count(" y_jaw x_jaw mlc") == 4 and "TmpPhsp = 1" in deck
    assert "enhance regions = -2" not in deck
    assert deck.count("boundary tolerance = 1e-05") == 2
    meta = json.loads((out / "study.json").read_text())
    meta["source"]["source_intervals_zero_based_half_open"][1][0] = 1
    (out / "study.json").write_text(json.dumps(meta))
    with pytest.raises(ValueError, match="agree"):
        restore(out)


def test_leaf_pitch_and_invalid_shapes():
    assert len(EDGES) == 61
    np.testing.assert_array_equal(np.diff(EDGES), [5] * 14 + [2.5] * 32 + [5] * 14)
    for k in (
        {"jaws_mm": (25, -25, -5, 5)},
        {"jaws_mm": (0, 3, -111, 1)},
        {"tips_mm": [(0, 0)] * 60},
        {"tips_mm": [(-1, 1)] * 59},
        {"tips_mm": [(0, 171)] * 60},
        {"tips_mm": [(0, np.nan)] * 60},
        {"tips_mm": [(-55, -51)] * 60},
    ):
        with pytest.raises(ValueError):
            Field(**k)


def test_per_record_normalization_and_covariance():
    rows = np.random.default_rng(410).exponential(size=(1200, 3))
    rows[:800, 0] = 0
    blocks = rows.reshape((-1, tb.BATCH, 3)).sum(axis=1)
    masses = np.array([0.064, 0.62, 0.00075])
    m = Moments(len(blocks), blocks.sum(axis=0), blocks.T @ blocks)
    report = evaluate(m, masses, records=True)
    assert report["records"] == 1200 and report["statistical_blocks"] == 12
    scores = blocks * 1.602e-10 / tb.BATCH / masses
    assert "histories" not in report
    np.testing.assert_allclose(
        [v["dose"] for v in report["scores"].values()],
        rows.mean(axis=0) * 1.602e-10 / masses,
    )
    np.testing.assert_allclose(
        report["score_covariance"], np.cov(scores.T) / len(blocks), rtol=1e-12
    )


@pytest.mark.parametrize(
    "args",
    [
        ["--offset", "2"],
        ["--records", "1000"],
        ["--truebeam", "bad", "--energy-mev", "6"],
        ["--resume", "--truebeam", "bad"],
    ],
)
def test_incompatible_cli_options(tmp_path, args, monkeypatch):
    from dosimetry.cli import main

    monkeypatch.setattr(
        sys, "argv", ["dosimetry", "a19-study", "--out", str(tmp_path / "study"), *args]
    )
    with pytest.raises(SystemExit) as err:
        main()
    assert err.value.code == 2
    assert not (tmp_path / "study").exists()


@native
def test_actual_source_and_collimator_rays(pair, tmp_path):
    house = Path(os.environ["HEN_HOUSE"])
    config = Path(os.environ["EGS_CONFIG"]).read_text()
    machine = re.search(r"(?m)^\s*my_machine\s*=\s*([\w.+-]+)", config)[1]
    lib = house / "egs++/dso" / machine
    exe = tmp_path / "probe"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O2",
            Path(__file__).with_name("a19_downstream.cpp"),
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
    x, y = np.random.default_rng(785).uniform(-190, 190, size=(2, 10000))
    tb.stage(study(pair).beam, 1, 60000, tmp_path)
    fields = [
        Field(),
        Field(
            (-60, 40, -35, 55),
            tuple(
                (-25 - 0.5 * i, 20 + 0.3 * i) if 12 < i < 46 else (0, 0)
                for i in range(60)
            ),
        ),
    ]
    for field in fields:
        deck = tmp_path / "probe.egsinp"
        deck.write_text(render(study(pair, field)))
        a, b, c, d = field.jaws_mm
        left, right = np.array(field.tips_mm)[
            np.clip(np.searchsorted(EDGES, y) - 1, 0, 59)
        ].T
        expected = (
            ((y < c) | (y > d)).astype(int)
            + 2 * ((x < a) | (x > b))
            + 4 * ((x < left) | (x > right) | (y < -110) | (y > 110))
        )
        rays = "".join(
            f"{u:.16g} {v:.16g} {bits}\n" for u, v, bits in zip(x, y, expected)
        )
        subprocess.run([exe, deck], input=rays, text=True, cwd=tmp_path, check=True)


@native
def test_run_replay_and_offline_analysis(pair, tmp_path):
    s = study(pair)
    out = tmp_path / "two jobs"
    prepare(s, out)
    execute(s, out, 2)
    first = directory(out, 0)
    receipt = check_job(s, 0, first)
    assert (
        receipt["source"]["slice_sha256"]
        != check_job(s, 1, directory(out, 1))["source"]["slice_sha256"]
    )
    log = (first / "engine.log").read_text()
    for bad in (
        log + "\nreached the end of the phase space",
        log.replace("from tb6x", "from wrong"),
        log.replace("last case = 600", "last case = 60000"),
        log.replace("fluence = 60000", "fluence = 6"),
    ):
        with pytest.raises(ValueError):
            check_transport(bad, s, 0)
    assert read_job(first, s, 0).n == 600
    pair.unlink()
    pair.with_suffix(".IAEAheader").unlink()
    report = analyze(out)
    assert report["records"] == 120000 and report["statistical_blocks"] == 1200
    assert report["dose_unit"] == "Gy per sampled phase-space record"
    assert any("Primary IDs" in msg for msg in report["warnings"])
    assert all(
        (out / f"{k}.png").is_file()
        for k in ("comparison", "convergence", "collimation")
    )
    receipt["source"]["start_record"] = 2
    (first / "completed.json").write_text(json.dumps(receipt))
    with pytest.raises(ValueError, match="slice"):
        analyze(out)


def test_cli_preflight_and_dry_run(pair, tmp_path, monkeypatch, capsys):
    from dosimetry.cli import main

    monkeypatch.setattr(
        sys, "argv", ["dosimetry", "truebeam-check", str(pair.with_suffix(""))]
    )
    main()
    scan = json.loads(capsys.readouterr().out)
    assert scan["size_bytes"] == pair.stat().st_size
    rows = np.fromfile(pair, DTYPE)
    assert scan["mean_photon_energy_MeV_after_first"] == pytest.approx(
        rows["E"][abs(rows["type"]) == 1].mean(dtype=float)
    )
    leaves = tmp_path / "leaves.json"
    leaves.write_text(json.dumps([[-40, 40]] * 60))
    out = tmp_path / "IAEA preview"
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "dosimetry",
            "a19-study",
            "--truebeam",
            str(pair),
            "--leaves",
            str(leaves),
            "--jaws-mm",
            "-30",
            "50",
            "-40",
            "45",
            "--repeats",
            "2",
            "--records",
            "50000",
            "--offset",
            "12001",
            "--out",
            str(out),
        ],
    )
    main()
    assert json.loads((out / "source_check.json").read_text()) == scan
    s = restore(out)
    assert s.interval(1) == (62001, 112001)
    assert s.beam.field.tips_mm[1] == (-40, 40)
    assert s.beam.field.jaws_mm == (-30, 50, -40, 45)
    assert not (out / "engine.json").exists()
