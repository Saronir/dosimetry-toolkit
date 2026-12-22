"""Analytic fixtures plus an optional test that executes the unmodified egs_app."""

from __future__ import annotations

import argparse
import csv
import json
import os
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from dosimetry.head.analysis import _correlation, extract, read_case
from dosimetry.head.cli import generate, register
from dosimetry.head.deck import render
from dosimetry.head.model import aperture, grid_mm, load_model, validate
from dosimetry.head.primary import line_of_sight, reference, sample_photons
from dosimetry.head.transport import FIELDS, check_log, checked_grid, seeds_for


class HeadTest(unittest.TestCase):
    def setUp(self):
        self.m = load_model()
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)

    def args(self, *other):
        parser = argparse.ArgumentParser()
        register(parser.add_subparsers())
        return parser.parse_args(
            ["head", "--out", str(self.tmp / "case data"), "--rays", "3000", "--no-plots", *other]
        )

    def test_nominal_area_and_axes(self):
        models = [aperture(self.m, name) for name in FIELDS]
        self.assertEqual([a["area_mm2"] for a in models], [10000, 3600, 3225, 3225, 0])
        np.testing.assert_allclose(models[1]["centroid_mm"], [20, -10])
        x, y = models[2]["centroid_mm"]
        np.testing.assert_allclose(models[3]["centroid_mm"], [-y, x])
        self.assertIsNone(models[4]["centroid_mm"])

    def test_source_and_units(self):
        p = sample_photons(self.m, 40000, 8)
        s, u = p["origin_mm"], p["direction"]
        np.testing.assert_allclose(np.linalg.norm(u, axis=1), 1)
        self.assertTrue((u[:, 2] > 0).all())
        self.assertTrue((s[:, 2] == -1000).all())
        r2 = (s[:, :2] ** 2).sum(1)
        self.assertLessEqual(r2.max(), 0.6**2)
        self.assertAlmostEqual(r2.mean(), 0.18, delta=0.003)
        np.testing.assert_allclose(s[:, :2] + 1000 * u[:, :2] / u[:, 2:], p["target_xy_mm"], atol=1e-12)
        np.testing.assert_allclose(p["weight_sr"], 0.16**2 * u[:, 2] ** 3)
        self.assertAlmostEqual(p["energy_MeV"].mean(), 1.7155, delta=0.027)
        self.assertLess(np.max(np.abs(p["target_xy_mm"])), 80)
        np.testing.assert_array_equal(p["energy_MeV"], sample_photons(self.m, 40000, 8)["energy_MeV"])

    def test_point_and_shifted_spot(self):
        t = np.array([[0.0, 0.0], [49.5, 1.0], [-51.0, 0.0]])
        np.testing.assert_array_equal(line_of_sight(self.m, "open", t * 0, t), [1, 1, 0])
        np.testing.assert_array_equal(line_of_sight(self.m, "open", [[0.6, 0]] * 3, t), [1, 0, 0])
        np.testing.assert_array_equal(line_of_sight(self.m, "closed", t * 0, t), [0, 0, 0])
        np.testing.assert_array_equal(line_of_sight(self.m, "offset", t * 0, t), [1, 1, 0])

    def test_row_transition_inside_mlc(self):
        # Projected y traverses a narrow closed middle row. Both faces alone look open.
        self.m["leaf_edges_mm"] = [-100, 0.54, 0.58, 100]
        for f in self.m["fields"].values():
            f["tips_mm"] = [[-10, 10], [0, 0], [-10, 10]]
        validate(self.m)
        yes = line_of_sight(self.m, "open", [[0, 0], [0, 0.6]], [[0, 0], [0, 0]])
        np.testing.assert_array_equal(yes, [True, False])

    def test_rotated_hand(self):
        points = np.array([[0.0, -33.0], [24.0, 14.0], [-12.0, -14.0], [-25.0, -10.0]])
        a = line_of_sight(self.m, "stair", points * 0, points)
        np.testing.assert_array_equal(a, [True, True, False, False])
        after = np.column_stack([-points[:, 1], points[:, 0]])
        np.testing.assert_array_equal(a, line_of_sight(self.m, "rotated", points * 0, after))
        img = np.zeros((5, 5))
        img[2, 4] = 1
        q = np.zeros((5, 5))
        q[4, 2] = 1
        self.assertAlmostEqual(_correlation(np.rot90(img, -1), q), 1.0)
        self.assertLess(_correlation(np.rot90(img, 1), q), 0.0)

    def test_reject_bad_inputs(self):
        for key, val in [
            ("sad_mm", 0),
            ("x_jaw_z_mm", [300, 430]),
            ("mlc_z_mm", [500, 500]),
            ("block_half_width_mm", 35),
        ]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate(dict(self.m, **{key: val}))
        for key, val in [
            ("target_half_width_mm", 40),
            ("radius_mm", float("nan")),
            ("energy_edges_MeV", [2, 1]),
            ("bin_probabilities", [1, 2]),
        ]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate(dict(self.m, source=dict(self.m["source"], **{key: val})))
        self.m["fields"]["open"]["tips_mm"][0] = [2, 1]
        with self.assertRaisesRegex(ValueError, "tips"):
            validate(self.m)

    def test_deck(self):
        for name in FIELDS:
            s = render(self.m, name, 10000, seeds_for(name, 91))
            self.assertEqual(s.count(":start "), s.count(":stop "))
            for item in (
                "type = EGS_ConeStack",
                "egs_collimated_source",
                "radius = 0.06",
                "translation = 0 0 -100",
                "rectangle = -8 -8 8 8",
                "spectrum mode = 0",
                "charge = 0",
                "name = synthetic_" + name,
                "geometry name = water",
                "inscribed geometries = water primary y_jaw x_jaw mlc",
                "file type = 3ddose",
            ):
                self.assertIn(item, s)
            self.assertEqual("dimensions = mlc_body tips rows" in s, name != "closed")
        self.assertEqual(len(set(seeds_for(n, 25) for n in FIELDS)), 5)
        for n, seeds in [(31, (1, 2)), (10, (0, 8)), (10, (1, 30081)), (200, (31328, 1))]:
            with self.assertRaises(ValueError):
                render(self.m, "open", n, seeds)

    def test_generate_only(self):
        args = self.args("--save-rays")
        generate(args)
        out = args.out
        with np.load(out / "primaries.npz", allow_pickle=False) as p:
            self.assertFalse(p["clear_closed"].any())
            self.assertTrue(p["clear_stair"].any())
        self.assertFalse(list(out.rglob("*.3ddose")))
        self.assertEqual(load_model(out / "model.json"), self.m)
        for name in FIELDS:
            xml = ET.parse(out / name / "machine.xml")
            self.assertEqual(len(xml.find("leaves").get("edges").split()), 41)
            with (out / name / "delivery.csv").open() as fp:
                rows = list(csv.reader(fp))
            self.assertEqual(len(rows), 3)
            self.assertTrue(all(len(r) == 90 for r in rows))
            self.assertEqual(float(rows[1][3]), self.m["fields"][name]["collimator_deg"])
        with self.assertRaises(FileExistsError):
            generate(args)

    def test_point_source(self):
        self.m["source"]["radius_mm"] = 0
        self.m["water"]["ssd_mm"] = 900
        self.assertIn("position = 0 0 -90", render(self.m, "open", 100, (10, 1)))
        self.assertIn("translation = 0 0 10", render(self.m, "open", 100, (10, 1)))
        data = reference(self.m, FIELDS, self.tmp, 20000, 2026, False)
        for field in data["fields"].values():
            self.assertEqual(field["sample_point_fraction"], field["spot_geometric_fraction"])
            self.assertTrue(field["point_inside_6se"])

    def test_incomplete_logs_rejected(self):
        log = """0 AIR700ICRU AE=0.70
1 H2O700ICRU AE=0.70
2 W700ICRU AE=0.70
Global Ecut 0.7
Global Pcut 0.01
initial seeds = 98 81
last case = 1000 fluence = 0.1
Writing dose data for water
synthetic_open.3ddose
Finished simulation
finishSimulation(egs_app) 0"""
        self.assertEqual(check_log(log, "open", 1000, [98, 81], 1000), 0.1)
        for old, new in [
            ("Finished", "Stopped"),
            ("1000 ", "990 "),
            ("0.1", "1.0"),
            ("0.7\n", "0.2\n"),
            ("98 81", "98 80"),
            ("W700", "PB700"),
            ("open.", "offset."),
            (") 0", ") 1"),
            ("Finished", "Warning: Finished"),
        ]:
            with self.subTest(old=old), self.assertRaises(ValueError):
                check_log(log.replace(old, new), "open", 1000, [98, 81], 1000)

    def test_score_shape_and_depth(self):
        self.m["water"].update(nxy=5, nz=3)
        score = self.tmp / "mini.3ddose"
        header = "5 5 3\n" + "\n".join(" ".join(map(str, e / 10)) for e in grid_mm(self.m)) + "\n"
        data = " ".join(map(str, np.repeat([1.0, 2.0, 3.0], 25))) + "\n" + ".05 " * 75
        score.write_text(header + data)
        g = checked_grid(self.m, score)
        info, c = extract(self.m, g)
        np.testing.assert_allclose(c["depth"], [1, 2, 3])
        np.testing.assert_allclose(c["upper"], [0.05, 0.10, 0.15])
        np.testing.assert_allclose(info["centroid_mm"], [0, 0])
        score.write_text(header + "0 " * 150)
        with self.assertRaisesRegex(ValueError, "No water energy"):
            checked_grid(self.m, score)
        score.write_text(header + data)
        self.m["water"]["pitch_mm"] = 4
        with self.assertRaisesRegex(ValueError, "grid differs"):
            checked_grid(self.m, score)

    @unittest.skipUnless(
        os.getenv("DOSIMETRY_TEST_EGS") == "1", "Set DOSIMETRY_TEST_EGS=1 for native test"
    )
    def test_real_egs(self):
        args = self.args("--workers", "3", "--histories", "50000", "--run", "--check-geometry")
        generate(args)
        out = args.out
        r = json.loads((out / "water.json").read_text())
        self.assertGreater(r["stair_vs_rotated"]["pearson_after_positive_90_deg"], 0.7)
        self.assertLess(r["closed_over_open_central_slab"], 0.05)
        x, y = r["fields"]["offset"]["centroid_mm"]
        self.assertTrue(12 < x < 28 and -18 < y < -2)
        self.assertTrue((out / "geometry_check.json").is_file())
        (out / "open" / "model.egsinp").write_text("edited")
        with self.assertRaisesRegex(ValueError, "differs"):
            read_case(self.m, out, "open")


if __name__ == "__main__":
    unittest.main()
