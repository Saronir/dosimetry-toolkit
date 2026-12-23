"""Numerical and boundary tests for water calibration. All data fabricated."""

import csv
import json
import math
from pathlib import Path

import numpy as np
import pytest

from dosimetry.beam.a19 import chamber_deck, radial_factor, sections
from dosimetry.beam.cli import bind_grid, calibrate
from dosimetry.beam.reference import kq_a19, read_json, reference
from dosimetry.beam.scans import read_scans, sample
from dosimetry.benchmark import make_demo
from dosimetry.dose import DoseGrid

DATA = Path(__file__).resolve().parents[1] / "simulations/beam"


@pytest.fixture
def beam():
    return read_json(DATA / "synthetic.json")


@pytest.mark.parametrize(
    "q,expected", [(67, 0.991), (73, 0.981), (77, 0.974), (81, 0.966)]
)
def test_table_i(q, expected):
    assert kq_a19(q) == pytest.approx(expected, abs=0.0005)


def test_unity_and_certificate(beam):
    c = beam["calibration"]
    c.update(
        high_nC=[10.0, 10.0],
        opposite_nC=[-10.0],
        low_nC=[10.0],
        ndw_co60_Gy_per_nC=0.05,
        temperature_C=22.0,
        pressure_kPa=101.33,
        Pelec=1.0,
        Pleak=1.0,
        Prp=1.0,
        high_V=300,
        low_V=150,
    )
    r = reference(beam, {})
    assert all(x == pytest.approx(1.0) for x in r["factors"].values())
    assert r["Gy_per_MU"] == pytest.approx(0.00495368375)
    c.update(opposite_nC=[-9.98], polarity_policy="match_uncorrected_certificate")
    r = reference(beam, {})
    assert r["factors"]["Ppol"] == 1 and r["measured_Ppol"] == pytest.approx(0.999)


def test_signed_charge_and_all_factors(beam):
    c = beam["calibration"]
    c.update(Prp=1.002, Pleak=0.9996)
    r = reference(beam, {})
    assert r["factors"]["Pion"] == pytest.approx(13.856 / (2 * 13.856 - 13.9))
    assert r["factors"]["Ppol"] == pytest.approx(13.8925 / 13.9)
    assert r["factors"]["PTP"] == pytest.approx(295 / 295.2 * 101.33 / 100.8)
    assert r["corrected_nC"] == pytest.approx(
        13.8925 * 1.003185635679 * 1.004576867445 * 1.0001 * 0.9996 * 1.002
    )
    assert r["repeat_sd_nC"] == pytest.approx(0.001)
    for k in ("high_nC", "opposite_nC", "low_nC"):
        c[k] = [-v for v in c[k]]
    assert reference(beam, {})["Gy_per_MU"] == pytest.approx(r["Gy_per_MU"])


@pytest.mark.parametrize(
    "key,v",
    [
        ("dd10x_percent", 63),
        ("dd10x_percent", 86),
        ("dd10x_percent", 0.67),
        ("low_nC", [-14]),
        ("low_nC", [-10]),
        ("low_nC", [13.85]),
        ("opposite_nC", [-13.89]),
        ("high_nC", [0]),
        ("high_nC", []),
        ("high_nC", [1, -1]),
        ("low_V", 0),
        ("low_V", 150),
        ("low_V", -300),
        ("high_V", -400),
        ("pressure_kPa", 760),
        ("temperature_C", float("nan")),
        ("MU_per_reading", 0),
        ("Pelec", True),
        ("Pleak", 0),
        ("ndw_co60_Gy_per_nC", 48e6),
        ("certificate_id", ""),
        ("polarity_policy", "auto"),
        ("Pion", 1),
    ],
)
def test_reject_bad_readings(beam, key, v):
    beam["calibration"]["Prp"] = 1.0
    beam["calibration"][key] = v
    with pytest.raises(ValueError):
        reference(beam, {})


def test_setup_and_direct_output(beam):
    beam["calibration"] = {
        "method": "independent_output",
        "report_id": "fixture",
        "Gy_per_MU": 0.0067,
    }
    assert reference(beam, {})["cGy_per_MU"] == pytest.approx(0.67)
    beam["calibration"]["Pelec"] = 1
    with pytest.raises(ValueError):
        reference(beam, {})
    del beam["calibration"]["Pelec"]
    beam["setup"]["medium"] = "solid water"
    with pytest.raises(ValueError):
        reference(beam, {})


def test_geometry_independent_frustum_volume():
    deck, info = chamber_deck()
    v = 0
    wire = 0
    indices = []
    for i, l in enumerate(sections()):
        assert l.end > l.start
        assert len(l.media) == len(l.top) == len(l.bottom)
        for radii in (l.top, l.bottom):
            assert min(radii) > 0 and all(np.diff(radii) > 0)
        if "air" not in l.media:
            continue
        j = l.media.index("air")
        indices.append(i * 3 + j)
        a, b = l.top[j], l.bottom[j]
        v += (l.end - l.start) * math.pi * (a * a + a * b + b * b) / 3
        if j:
            assert l.top[0] == l.bottom[0] == 0.5
            wire += l.end - l.start
    assert wire == pytest.approx(21.6)
    assert v - wire * math.pi / 4 == pytest.approx(620)
    assert indices == info["local_air_regions"]
    assert info["cavity_mass_g"] == pytest.approx(0.620 * 1.20478997e-3)
    assert "set label = a19_air " + " ".join(map(str, indices)) in deck
    assert deck.count(":start layer:") == len(sections())


def test_profiles(beam):
    x = np.arange(-15, 16)
    assert radial_factor(x, 100.0 + 0.1 * x) == pytest.approx(1.0, abs=1e-10)
    assert radial_factor(x, 100.0 - 0.01 * x * x) > 1
    assert radial_factor(x, 100.0 + 0.01 * x * x) < 1
    with pytest.raises(ValueError, match="span"):
        radial_factor([-5, 0, 5], [1, 1, 1])
    scans = read_scans(DATA / "scans.csv", beam)
    assert reference(beam, scans)["factors"]["Prp"] == pytest.approx(1.00047614)
    beam["mode"] = "FFF"
    with pytest.raises(ValueError, match="FFF"):
        reference(beam, scans)


@pytest.mark.parametrize(
    "old,new",
    [
        ("6X-test", "10X"),
        (",100,0,1\n", ",100,0,1.1\n"),
        (",15,0,100\n", ",15,0,1\n"),
        (",5,0,84", ",15,0,84"),
        (",5,0,84", ",5,0,nan"),
        ("position_mm", "position_cm"),
        (",0,100\n", ",0,99.9\n"),
    ],
)
def test_invalid_scans(tmp_path, beam, old, new):
    p = tmp_path / "bad.csv"
    p.write_text((DATA / "scans.csv").read_text().replace(old, new))
    with pytest.raises(ValueError):
        read_scans(p, beam)


def test_interpolate():
    x = np.array([-1.0, 0.0, 2.0])
    y = np.array([-2.0, 0.0, 1.0])
    z = np.array([-10.0, -3.0, 8.0])
    g = DoseGrid(x, y, z, None, None)
    a, b, c = g.centers
    g.dose = 50 + 2 * a + 3 * b[:, None] + 4 * c[:, None, None]
    assert sample(g, 0, 0, 100) == pytest.approx(50)
    assert sample(g, 5, -5, 100) == pytest.approx(49.5)
    with pytest.raises(ValueError):
        sample(g, 0, 0, 0)


def test_demo(tmp_path, beam):
    water = make_demo(tmp_path / "demo.3ddose")
    out = tmp_path / "result"
    result = calibrate(
        DATA / "synthetic.json", out, DATA / "scans.csv", water, DATA / "grid.json"
    )
    assert (
        json.loads((out / "reference.json").read_text())["result"] == result["result"]
    )
    with np.load(out / "reference_water.npz") as saved:
        assert str(saved["provenance"]) == "synthetic"
        assert saved["dose_water_Gy_per_MU_zyx"][
            39:41, 19:21, 19:21
        ].mean() == pytest.approx(0.00666184548)
    with (out / "comparison.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 27
    assert float(rows[4]["delta_pp"]) == pytest.approx(4.04484023)
    with pytest.raises(FileExistsError):
        calibrate(DATA / "synthetic.json", out, DATA / "scans.csv")
    for k in (
        "beam_id",
        "machine_id",
        "mode",
        "provenance",
        "setup",
        "normalization",
        "sha256",
    ):
        meta = read_json(DATA / "grid.json")
        meta[k] = "wrong"
        with pytest.raises(ValueError):
            bind_grid(beam, meta, water, 0.0067)


def test_native_a19(tmp_path):
    import os
    import re
    import subprocess

    if os.environ.get("DOSIMETRY_TEST_EGS") != "1":
        pytest.skip("requires EGSnrc C++ geometry libraries")
    house = Path(os.environ["HEN_HOUSE"])
    config = Path(os.environ["EGS_CONFIG"]).read_text()
    machine = re.search(r"(?m)^\s*my_machine\s*=\s*([\w.+-]+)", config)[1]
    lib = house / "egs++/dso" / machine
    exe = tmp_path / "check"
    src = Path(__file__).with_name("a19_geometry.cpp")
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
    deck = tmp_path / "a19.egsinp"
    deck.write_text(chamber_deck()[0])
    subprocess.run([exe, deck], check=True)


def test_measured_template_and_crossovers(tmp_path, beam):
    with pytest.raises(ValueError):
        reference(read_json(DATA / "template.json"), {})
    beam["provenance"] = "measured"
    with pytest.raises(ValueError, match="synthetic"):
        reference(beam, {})
    beam.update(machine_id="Unit-A", beam_id="X6")
    beam["calibration"] = {
        "method": "independent_output",
        "report_id": "example",
        "Gy_per_MU": 0.0065,
    }
    assert reference(beam, {})["Gy_per_MU"] == 0.0065
    grid = read_json(DATA / "grid.json")
    grid.update(provenance="measured", machine_id="Unit-A", beam_id="X6")
    with pytest.raises(ValueError, match="unscaled"):
        bind_grid(beam, grid, tmp_path / "unread", 0.0065)
    with pytest.raises(ValueError, match="together"):
        calibrate(DATA / "synthetic.json", tmp_path / "out", water=tmp_path / "unread")


def test_duplicate_key(tmp_path):
    p = tmp_path / "record"
    p.write_text('{"MU":1,"MU":2}')
    with pytest.raises(ValueError, match="Duplicate"):
        read_json(p)
