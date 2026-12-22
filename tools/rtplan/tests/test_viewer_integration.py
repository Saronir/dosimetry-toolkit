"""Offline regression tests across the decoder, mapping, viewer and DICOM boundaries."""
from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path
import struct
import sys
import tempfile
import unittest

import numpy as np
import pydicom

from check_reconstruction import check
from coordinate_transform import prepare, read_profile
from export_viewer import HEADER, log_frames, main as export, plan_frames, unwrapped
from reconstruct_full_plan import main as full
from reconstruct_rtplan import digest, load_npz, read_trajectory, save_research_dicom
from reconstruct_tps_proxy import main as proxy
from test_full_plan import PROFILE, multi_fixture
from test_reconstruction import make_fixture


def binary_fixture(path, a):
    """Pylinac decoder fixture with synthetic v5 header and float32 samples. No vendor CRC."""
    n = len(a["snapshot"])
    axes = [*range(12), 40, 41, 42, 50]
    header = struct.pack("<16s16s3i16i16i5i", b"VOSTL", b"5.0", 1024, 20, len(axes),
                         *axes, *([1]*15 + [122]), 3, 1, 0, n, 3)
    meta = b"ID\tTEST-ID\r\nPlan\tDemo\r\nUID\t1.2\r\nMU\t1\r\nLeft\t0\r\nEnergy\t6X\r\nBeam\tTest\r\n"
    fields = ["collimator_deg", "gantry_deg", "jaw_y1_mm", "jaw_y2_mm", "jaw_x1_mm", "jaw_x2_mm",
              "couch_vertical_mm", "couch_longitudinal_mm", "couch_lateral_mm", "couch_rotation_deg",
              "couch_pitch_deg", "couch_roll_deg", "mu", "beam_hold", "control_point", "ca", "cb"]
    data = np.zeros((n, 137, 2), dtype="<f4")
    for j, kind in enumerate(("expected", "actual")):
        for i, f in enumerate(fields):
            data[:, i, j] = a.get(f + "_" + kind, np.zeros(n)) / (10 if f.endswith("_mm") else 1)
        data[:, 17:, j] = a["mlc_" + kind + "_mm"] / 10
    subbeam = struct.pack("<iffi512s32x", 0, float(a["mu_actual"][-1]), .02*n, 0, b"SYNTHETIC")
    path.write_bytes((header + meta).ljust(1024, b"\x00") + subbeam + data.tobytes())


class TestViewer(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        _, self.paths, self.source, self.manifest = multi_fixture(self.root)
        self.common = ["--plan", str(self.source), "--accept-experimental-mapping"]
        self.raw = self.root / "mapped"

    def reconstruct(self, write=False):
        return full(self.common + ["--manifest", str(self.manifest), "--mapping", str(PROFILE),
                                   "--out", str(self.raw)] +
                    (["--confirm-phantom", "--write-dicom"] if write else []))

    def test_angle_and_bank_order_independent_of_writer(self):
        _, p, pm, a, meta = make_fixture()
        data, _ = prepare(p, pm, a, meta, read_profile(PROFILE))
        f = log_frames(p, data, "actual")
        np.testing.assert_allclose(f[:, 2], [350.01, 352.51, 352.51, 360.01, 385.01, 400.01])
        np.testing.assert_allclose(f[:, 3:5], np.tile([17.01, .01], (6, 1)), atol=1e-10)
        np.testing.assert_allclose(f[0, 5:9], [-40, 50, -30, 35])
        np.testing.assert_array_equal(f[:, 9], [1, 0, 1, 1, 1, 0])
        np.testing.assert_allclose(f[:, 10:70], -a["mlc_actual_mm"][:, 60:])
        np.testing.assert_allclose(f[:, 70:130], a["mlc_actual_mm"][:, :60])
        np.testing.assert_allclose(data["collimator_deg_actual"], 17)
        np.testing.assert_allclose(data["couch_rotation_deg_actual"], 0)
        np.testing.assert_allclose(unwrapped([1, 0, 359, 358]), [1, 0, -1, -2])
        with self.assertRaisesRegex(ValueError, "180"):
            unwrapped([5, 185])
        p["normalized_meterset"][1] = 0
        self.assertIsNone(plan_frames(p, data))

    def test_metadata_and_subbeam_guards(self):
        _, p, pm, a, meta = make_fixture()
        for key, value in (("axis_enum", [11, 0]), ("samples_per_axis", [123]),
                           ("subbeam_count", 2), ("truncated", True)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                prepare(p, pm, a, dict(meta, **{key: value}), read_profile(PROFILE))

    def test_raw_manifest_mapped_and_single_beam_match(self):
        self.reconstruct()
        for name, args in (
                ("manifest", ["--manifest", str(self.manifest)]),
                ("session", ["--mapped-dir", str(self.raw)]),
                ("single", ["--trajectory", str(self.paths[1]), "--beam-number", "1", "--fraction-group", "1"])):
            dest = self.root / name
            export(self.common + args + ["--out", str(dest)])
            info = json.loads((dest / "session.json").read_text())
            self.assertFalse(info["clinical_use"])
            self.assertEqual(len(info["beams"]), 1 if name == "single" else 4)
            self.assertNotIn("SYNTHETIC_NOT_EXPORTED", str(info))
            for key in ("actual", "expected", "plan"):
                path = dest / "beam_0001" / f"{key}.csv"
                self.assertEqual(digest(path), info["beams"][0][key]["sha256"])
                self.assertEqual(path.read_bytes(), (self.root / "manifest" / "beam_0001" / path.name).read_bytes())
                with path.open() as f:
                    lines = list(csv.reader(f))
                self.assertEqual(lines[0][:130], HEADER)
                self.assertEqual(len(lines), 7)
                self.assertEqual(lines[-1][9], "0")
            self.assertFalse(list(dest.rglob("*.dcm")))
        with self.assertRaises(SystemExit):
            export(self.common + ["--mapped-dir", str(self.raw), "--out", str(self.root/"session")])

    def test_movie_uses_signed_viewer_coordinates_once(self):
        sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "delivery"))
        from animate_delivery import load_session, movie_states
        dest = self.root / "movie"
        export(self.common + ["--manifest", str(self.manifest), "--out", str(dest)])
        session = dest / "session.json"
        data = load_session(session, 1)
        q = movie_states(data, np.array([0, 1]), np.array([0., .5]), "expected")
        self.assertAlmostEqual(q["gantry_deg"][1], 7.6)
        self.assertAlmostEqual(q["collimator_deg"][0], 17.)
        self.assertAlmostEqual(q["jaw_x1_mm"][0], 41.)
        log = load_npz(self.paths[1])
        np.testing.assert_allclose(q["left"][0], -log["mlc_expected_mm"][0, 60:])
        np.testing.assert_allclose(q["right"][0], log["mlc_expected_mm"][0, :60])
        with (dest / "beam_0001" / "actual.csv").open("a") as f:
            f.write("changed")
        with self.assertRaisesRegex(ValueError, "Modified"):
            load_session(session, 1)

    def test_changed_map_rejected_even_if_mu_unchanged(self):
        self.reconstruct()
        path = self.raw / "beam_0001/mapped_trajectory.npz"
        m = load_npz(path)
        m["device_MLCX_positions_mm_expected"][1, 23] += 1
        np.savez_compressed(path, **m)
        for cmd, name in ((export, "viewer"), (proxy, "proxy")):
            with self.assertRaises(SystemExit):
                cmd(self.common + ["--mapped-dir", str(self.raw), "--out", str(self.root/name)])
            self.assertFalse((self.root/name).exists())

    def test_legacy_map_support_and_warning(self):
        self.reconstruct()
        path = self.raw / "full_reconstruction_summary.json"
        obj = json.loads(path.read_text())
        del obj["mapped_hashes_required"]
        for row in obj["beams"].values():
            del row["mapped_trajectory_sha256"]
        path.write_text(json.dumps(obj))
        dest = self.root / "legacy"
        export(self.common + ["--mapped-dir", str(self.raw), "--out", str(dest)])
        self.assertTrue(json.loads((dest / "session.json").read_text())["legacy_maps_without_hashes"])

    def test_rp_readback_and_corruption(self):
        self.reconstruct(True)
        rp = self.raw / "RP_RESEARCH_FULL_expected.dcm"
        original = digest(self.source)
        result = check(self.source, self.raw, rp, "expected")
        self.assertEqual(result["total_control_points"], 24)
        with self.assertRaisesRegex(ValueError, "stream"):
            check(self.source, self.raw, rp, "actual")
        ds = pydicom.dcmread(rp)
        self.assertIn("OperatorsName", ds)
        self.assertIn("PositionReferenceIndicator", ds)
        del ds.OperatorsName
        save_research_dicom(ds, self.root / "older.dcm")
        older = check(self.source, self.raw, self.root / "older.dcm", "expected")
        self.assertEqual(older["missing_type2_attributes"], ["OperatorsName"])
        self.assertTrue(older["numeric_roundtrip_passed"])
        self.assertEqual(older["beams"]["1"]["gantry_reversals"], 0)
        cps = ds.BeamSequence[0].ControlPointSequence
        self.assertEqual(len(cps[0].BeamLimitingDevicePositionSequence), 3)
        self.assertEqual([d.RTBeamLimitingDeviceType for d in cps[1].BeamLimitingDevicePositionSequence], ["MLCX"])
        for tag, value in (("GantryRotationDirection", "CC"), ("PatientSupportAngle", ""),
                           ("BeamLimitingDeviceAngle", 99)):
            bad = pydicom.dcmread(rp)
            setattr(bad.BeamSequence[0].ControlPointSequence[0], tag, value)
            dest = self.root / (tag + ".dcm")
            save_research_dicom(bad, dest)
            with self.assertRaises(ValueError):
                check(self.source, self.raw, dest, "expected")
        dest = self.root / "proxy"
        proxy(self.common + ["--mapped-dir", str(self.raw), "--out", str(dest), "--kind", "actual",
                             "--write-dicom", "--confirm-isolated-phantom-research"])
        rp = dest / "RP_RESEARCH_TPS_PROXY_actual.dcm"
        result = check(self.source, self.raw, rp, "actual", proxy=True)
        self.assertEqual(result["total_control_points"], 16)
        self.assertIn("proxy_vs_raw_irradiating_endpoint_residuals", result)
        self.assertEqual(digest(self.source), original)

    @unittest.skipUnless(importlib.util.find_spec("pylinac") and pydicom.__version__.startswith("2."),
                         "Binary decoder uses the optional pylinac environment")
    def test_binary_to_four_beam_rp(self):
        manifest = json.loads(self.manifest.read_text())
        for row in manifest["beams"]:
            path = Path(row["trajectory"])
            a = load_npz(path)
            a["beam_hold_actual"][1] = 2
            path = path.with_suffix(".bin")
            binary_fixture(path, a)
            decoded, meta = read_trajectory(path)
            self.assertEqual(meta["snapshot_count"], 6)
            self.assertNotIn("TEST-ID", str(meta))
            np.testing.assert_allclose(decoded["mlc_actual_mm"], a["mlc_actual_mm"], atol=3e-6)
            np.testing.assert_allclose(decoded["beam_hold_actual"], a["beam_hold_actual"])
            row["trajectory"] = str(path)
        self.manifest.write_text(json.dumps(manifest))
        with self.assertRaises(SystemExit):
            self.reconstruct(write=True)
        self.assertFalse(self.raw.exists())
        full(self.common + ["--manifest", str(self.manifest), "--mapping", str(PROFILE),
                            "--out", str(self.raw), "--kind", "expected", "--write-dicom", "--confirm-phantom"])
        result = check(self.source, self.raw, self.raw / "RP_RESEARCH_FULL_expected.dcm", "expected")
        self.assertTrue(result["numeric_roundtrip_passed"])
        export(self.common + ["--trajectory", manifest["beams"][0]["trajectory"], "--beam-number", "1",
                              "--fraction-group", "1", "--out", str(self.root / "binary_session")])


if __name__ == "__main__":
    unittest.main()
