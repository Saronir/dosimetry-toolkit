"""CT-to-voxel calibration, coordinate and native transport regressions."""

import copy
import json
import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from dosimetry.head.analysis import read_case
from dosimetry.head.arc import Spec, job_input, schedule
from dosimetry.head.arc_io import execute, verify_arc
from dosimetry.head.ct import (
    PHANTOM,
    REPORT,
    SHAPE,
    VOXELS,
    Calibration,
    pack,
    read_voxels,
    verify_phantom,
)
from dosimetry.head.ct_calibration import measure
from dosimetry.head.ct_dicom import convert
from dosimetry.head.ct_fixture import make_demo
from dosimetry.head.transport import executable, run_field

BASE = Path(__file__).resolve().parents[1] / "simulations/ct"
DEMO = BASE / "demo"
native = pytest.mark.skipif(
    os.getenv("DOSIMETRY_TEST_EGS") != "1", reason="requires native egs_app"
)


def load(name):
    return json.loads((BASE / name).read_text())


@pytest.fixture
def calibration():
    return Calibration(load("example-calibration.json"))


@pytest.fixture(scope="module")
def series(tmp_path_factory):
    pytest.importorskip("pydicom")
    path = tmp_path_factory.mktemp("test") / "reference ct"
    make_demo(path)
    return path


def test_measure_and_import(series, tmp_path):
    cal, rows = measure(series, load("inserts.json"))
    assert cal.config == load("example-calibration.json")
    assert [row["n"] for row in rows] == [184, 532, 106, 264, 268, 68, 388]
    assert all(row["sd_hu"] == 0 for row in rows)
    out = tmp_path / "ct"
    report = convert(series, out, cal, centre_volume=True)
    assert report["source"]["isocentre_lps_mm"] == [12, -8, 25]
    assert report["source"]["spacing_src_mm"] == [2.5, 2, 1.6]
    assert report["source"]["outside_fraction"] == 0.0
    assert report["mass_g"] == pytest.approx(4681.0469, abs=0.001)
    text = (out / REPORT).read_text()
    for token in ("SYNTHETIC^TEST", "OFFLINE-PHANTOM", "ReferenceUID", "InstanceUID", str(series)):
        assert token not in text
    assert (out / PHANTOM).read_bytes() == (DEMO / PHANTOM).read_bytes()
    verify_phantom(out)
    hu, rho, m = read_voxels(out)
    for xyz, expected in [
        ((0, 0, 0), (0, 1.0, 3)),
        ((-35, 0, -5), (-740, 0.26, 2)),
        ((30, 0, 10), (900, 1.85, 5)),
        ((10, -45, -10), (900, 1.85, 5)),
        ((10, 45, -10), (0, 1, 3)),
        ((5, 0, -45), (60, 1.05, 4)),
        ((-10, 0, 45), (-1000, 0.0012048, 1)),
    ]:
        idx = tuple(20 + i // 5 for i in xyz[::-1])
        np.testing.assert_allclose([hu[idx], rho[idx], m[idx]], expected, atol=1.0e-6)
    assert np.all(m[rho == np.float32(1.025)] == 4)
    assert np.count_nonzero(rho == np.float32(1.025)) == 63


def test_stored_order_and_material_ids():
    hu, rho, media = read_voxels(DEMO)
    tokens = (DEMO / PHANTOM).read_text().split()
    nm = int(tokens.pop(0))
    assert tokens[:nm] == load("demo/phantom.json")["media"]
    del tokens[: 2 * nm]
    assert tokens[:3] == ["41"] * 3
    del tokens[:3]
    for _ in range(3):
        np.testing.assert_allclose(
            np.asarray(tokens[:42], dtype=float), np.arange(-10.25, 10.5, 0.5)
        )
        del tokens[:42]
    ids = np.frombuffer("".join(tokens[: 41 * 41]).encode(), dtype=np.uint8) - 48
    np.testing.assert_array_equal(ids.reshape(SHAPE), media)
    np.testing.assert_array_equal(
        np.asarray(tokens[41 * 41 :], dtype=np.float32).reshape(SHAPE), rho
    )
    assert hu.size == 41**3


@pytest.mark.parametrize("error", ["overlap", "outside", "small", "duplicate", "nonmonotone"])
def test_bad_references(series, error):
    ref = load("inserts.json")
    a, b = ref["inserts"][:2]
    if error == "overlap":
        b["centre_lps_mm"] = a["centre_lps_mm"]
    elif error == "outside":
        b["centre_lps_mm"][2] = 1000
    elif error == "small":
        b["radius_mm"] = 0.001
    elif error == "duplicate":
        b["mass_density_g_cm3"] = a["mass_density_g_cm3"]
    else:
        b["mass_density_g_cm3"] = 1.2
    with pytest.raises(ValueError):
        measure(series, ref)


@pytest.mark.parametrize(
    "key,idx,val",
    [
        ("hu", 1, -1000),
        ("hu", 0, float("nan")),
        ("mass_density_g_cm3", 1, -1),
        ("mass_density_g_cm3", 2, 0.1),
        ("min_density_g_cm3", 1, 0),
        ("media", 1, "INVALID"),
        ("media", 2, "LUNG700ICRU"),
    ],
)
def test_bad_calibrations(key, idx, val):
    table = load("example-calibration.json")
    table[key][idx] = val
    with pytest.raises(ValueError):
        Calibration(table)


def test_explicit_bounds(calibration, series, tmp_path):
    with pytest.raises(ValueError, match="extrapolation"):
        calibration.density(np.array([901.0]))
    with pytest.raises(ValueError, match="Choose either"):
        convert(series, tmp_path / "a", calibration)
    with pytest.raises(ValueError, match="outside"):
        convert(series, tmp_path / "b", calibration, iso_lps=[-500, 2, 3], pad_air=True)
    with pytest.raises(ValueError, match="cover"):
        convert(series, tmp_path / "c", calibration, iso_lps=[42, -8, 25])
    out = tmp_path / "air"
    report = convert(series, out, calibration, iso_lps=[42, -8, 25], pad_air=True)
    assert report["source"]["outside_fraction"] == pytest.approx((30 + 102.5 - 108.8) / 205)
    hu, rho, ids = read_voxels(out)
    assert np.all(hu[:, :, -1] == -1000)
    assert np.allclose(rho[:, :, -1], 0.0012048)
    assert np.all(ids[:, :, -1] == 1)


def _write(ds, path):
    import pydicom

    if int(pydicom.__version__.split(".")[0]) >= 3:
        ds.save_as(path, enforce_file_format=True)
    else:
        ds.save_as(path, write_like_original=False)


def mini(series, tmp_path, edit=None):
    import pydicom

    path = tmp_path / "small"
    path.mkdir()
    for i in range(5):
        ds = pydicom.dcmread(series / f"slice-{84 - i:03d}.dcm")
        ds.Rows = 5
        ds.Columns = 5
        ds.ImagePositionPatient = [-82, -82, -82 + i * 41]
        ds.PixelSpacing = [41, 41]
        ds.SpacingBetweenSlices = 41
        ds.SliceThickness = 41
        ds.RescaleSlope = 1
        ds.RescaleIntercept = 0
        grid = np.zeros((5, 5), dtype="<i2")
        grid[1, 3] = 900
        grid[4, 2] = -740
        if edit:
            grid = edit(i, ds, grid)
        ds.PixelData = grid.astype("<i2").tobytes()
        _write(ds, path / f"{i}.dcm")
    return path


def test_flip_swap_and_air_padding(series, calibration, tmp_path):
    def edit(i, ds, a):
        ds.ImageOrientationPatient = [0, -1, 0, -1, 0, 0]
        ds.ImagePositionPatient = [82, 82, -82 + i * 41]
        ds.add_new(0x00280120, "SS", -2048)
        ds.add_new(0x00280121, "SS", -2000)
        a[0, 0] = -2010
        return a[::-1, ::-1].T

    path = mini(series, tmp_path, edit)
    out = tmp_path / "ordered"
    info = convert(path, out, calibration, iso_lps=[0, 0, 0])
    hu, rho, m = read_voxels(out)
    assert hu[12, 20, 28] == 900 and hu[36, 20, 20] == -740
    assert info["source"]["padding_pixels"] == 5 and m[0, 20, 0] == 1
    # Voxel centred on (-20,-40) would be homogeneous here. At (20,-40)
    # the 5 mm cell straddles the 20.5 mm source boundary, 40% bone.
    assert hu[12, 20, 24] == pytest.approx(0.4 * 900)
    assert rho[12, 20, 24] == pytest.approx(0.4 * 1.85 + 0.6)
    assert rho[12, 20, 24] != pytest.approx(calibration.density(np.array([360.0]))[0])


@pytest.mark.parametrize(
    "fault",
    [
        "frame",
        "series",
        "position",
        "orientation",
        "tilt",
        "unit",
        "spacing",
        "gap",
        "slope",
        "localizer",
        "not_ct",
        "unmapped",
    ],
)
def test_malformed_series(series, tmp_path, calibration, fault):
    def change(i, ds, a):
        if i == 2:
            if fault == "frame":
                ds.FrameOfReferenceUID = "1.2.3"
            if fault == "series":
                ds.SeriesInstanceUID = "1.3.5"
            if fault == "position":
                ds.ImagePositionPatient[0] = 1
            if fault == "orientation":
                ds.ImageOrientationPatient = [0.6, 0.8, 0, -0.8, 0.6, 0]
            if fault == "tilt":
                ds.GantryDetectorTilt = 8
            if fault == "unit":
                ds.RescaleType = "US"
            if fault == "spacing":
                ds.SpacingBetweenSlices = 20
            if fault == "gap":
                ds.ImagePositionPatient[2] = 41
            if fault == "slope":
                ds.RescaleSlope = 0
            if fault == "localizer":
                ds.ImageType = ["ORIGINAL", "PRIMARY", "LOCALIZER"]
            if fault == "not_ct":
                ds.Modality = "MR"
            if fault == "unmapped":
                a[2, 3] = 901
        return a

    path = mini(series, tmp_path, change)
    with pytest.raises(ValueError):
        convert(path, tmp_path / "error", calibration, centre_volume=True)
    assert not (tmp_path / "error").exists()


def test_binding_and_tamper(tmp_path):
    out = tmp_path / "geometry"
    meta = execute(out, Spec(steps=12), phantom_dir=DEMO)
    assert meta == verify_arc(out)
    assert "water" not in meta and meta["phantom"] == verify_phantom(DEMO)
    assert "use egsphant densities = yes" in (out / "step-000/model.egsinp").read_text()
    for filename in (VOXELS, PHANTOM, REPORT):
        saved = (out / filename).read_bytes()
        (out / filename).write_bytes(saved + b" ")
        with pytest.raises(ValueError):
            verify_arc(out)
        (out / filename).write_bytes(saved)
    with pytest.raises(ValueError):
        verify_phantom(out, {"wrong": 1})
    assert verify_arc(DEMO, display_only=True)["phantom"] == meta["phantom"]


@native
def test_native_water_and_density_control(tmp_path, calibration):
    # Change density independently of composition using one water band.
    config = copy.deepcopy(calibration.config)
    config.update(min_density_g_cm3=[0, 0.03], media=["AIR700ICRU", "H2O700ICRU"])
    cal = Calibration(config)
    spec = Spec(
        start=0, sweep=0, collimator=0, amplitude=0, field="open", histories=30000, steps=12
    )
    job = schedule(spec)[0]
    app, _ = executable()

    def run(rho):
        root = tmp_path / f"native{rho}"
        phantom = None
        if rho is not None:
            pack(root, cal, np.zeros(SHAPE), np.full(SHAPE, rho), {})
            phantom = verify_phantom(root)
        m, deck = job_input(spec, job, phantom)
        folder = root / "step-000"
        folder.mkdir(parents=True)
        (folder / "model.egsinp").write_text(deck)
        run_field(
            m,
            root,
            "open",
            spec.histories,
            spec.seed,
            app,
            folder=folder,
            seed_pair=job["ranmar"],
            gantry=0,
            phantom=phantom,
        )
        return read_case(m, root, "open", folder=folder, gantry=0, phantom=phantom)[0]

    water, vox, denser = run(None), run(1.0), run(2.0)
    np.testing.assert_array_equal(water.dose, vox.dose)
    np.testing.assert_array_equal(water.rel_unc, vox.rel_unc)
    assert denser.dose[-8:].sum() < 0.8 * vox.dose[-8:].sum()


@native
def test_native_ct_resume(tmp_path):
    out = tmp_path / "ct arc"
    m = execute(out, Spec(steps=12, histories=3000), run=True, workers=2, phantom_dir=DEMO)
    assert verify_arc(out) == m
    (out / "arc.json").unlink()
    shutil.rmtree(out / "step-000")
    assert execute(out, run=True, resume=True) == m
    with (out / PHANTOM).open("ab") as f:
        f.write(b" ")
    with pytest.raises(ValueError, match="Phantom"):
        execute(out, run=True, resume=True)


def test_derived_scan_needs_hu_units(series, tmp_path, calibration):
    def edit(i, ds, a):
        del ds.RescaleType
        return a

    with pytest.raises(ValueError, match="HU"):
        convert(mini(series, tmp_path, edit), tmp_path / "missing", calibration, centre_volume=True)


def test_reject_air_only_and_collapsed_material_bands(tmp_path, calibration):
    with pytest.raises(ValueError, match="only air"):
        pack(tmp_path / "air", calibration, np.full(SHAPE, -1000.0), np.full(SHAPE, 0.0012048), {})
    config = copy.deepcopy(calibration.config)
    config["min_density_g_cm3"][3] = 0.75000000001
    with pytest.raises(ValueError, match="thresholds"):
        Calibration(config)
