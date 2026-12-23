"""MLC study tests. The transport-free cases are suitable for ordinary CI."""

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from dosimetry.dose import DoseGrid
from dosimetry.head.motion_mc import schedule
from dosimetry.head.study import Design
from dosimetry.head.study_analysis import (
    Observation,
    analyse,
    compare_profiles,
    geometry_scan,
    noise_metrics,
    observe,
    profile_stats,
)
from dosimetry.head.study_io import execute, verify


class StudyDesign(unittest.TestCase):
    def test_all_keeps_budget_and_streams_separate(self):
        d = Design(pattern="all")
        self.assertEqual(Design.from_manifest(d.manifest()), d)
        cases = d.cases()
        self.assertEqual(len(cases), 45)
        self.assertEqual(sum(c.budget for c in cases), 78300000)
        seeds = set()
        for case in cases:
            _, jobs = schedule(case.pattern, case.steps, case.seed, case.histories)
            self.assertEqual(len(jobs), case.states)
            self.assertEqual(sum(j["histories"] for j in jobs), case.budget)
            self.assertAlmostEqual(sum(j["weight"] for j in jobs), 1.0)
            if case.pattern == "picket":
                self.assertEqual([j["interval"] for j in jobs], [0, 2, 4, 6, 8])
            else:
                if case.states != 24:
                    self.assertEqual(case.budget, d.budget)
            for j in jobs:
                pair = tuple(j["ranmar"])
                self.assertNotIn(pair, seeds)
                seeds.add(pair)
        self.assertEqual(len(seeds), 987)
        self.assertEqual(
            len([c for c in cases if c.pattern == "bands" and c.states == 24 and c.budget == d.budget]), 3
        )

    def test_bad_settings(self):
        for options in (
            dict(budget=1200012),
            dict(budget=0),
            dict(repeats=1),
            dict(seed=31327),
            dict(steps=(12, 12, 24)),
            dict(steps=(24, 241)),
            dict(steps=(24, 12)),
            dict(steps=(25, 50)),
            dict(pattern="unknown"),
        ):
            with self.subTest(options=options), self.assertRaises(ValueError):
                Design(**options).cases()

    def test_manifest_job_substitution(self):
        meta = Design().manifest()
        meta["cases"][0]["seed"] += 1
        with self.assertRaisesRegex(ValueError, "manifest"):
            Design.from_manifest(meta)

    def test_exact_gap_integrals(self):
        results = {row["states"]: row for row in geometry_scan("bands")}
        self.assertEqual(len(results), 240)
        # Gaps of 5 and 15 mm alternate +/-5 MU with a 10 mm advance.
        self.assertAlmostEqual(results[12]["rms_mu"], np.sqrt(12.5))
        self.assertAlmostEqual(results[25]["max_mu"], 4.6)
        self.assertAlmostEqual(results[25]["rms_mu"], 1.441499219562744)
        self.assertNotEqual(results[25]["pixel_rms_mu"], results[25]["rms_mu"])
        for n in range(24, 241, 24):
            self.assertEqual(results[n]["max_mu"], 0)
            self.assertLess(results[n]["pixel_rms_mu"], 1e-12)
        self.assertEqual(geometry_scan("picket")[0]["max_mu"], 0)


class StudyAnalysis(unittest.TestCase):
    def test_fixed_regions_do_not_drop_zero_history_voxels(self):
        edges = np.arange(-12.25, 12.5, 0.5)
        z = np.arange(0, 20.5, 0.5)
        a = np.ones((40, 49, 49))
        a[4, 24, 24] = 0
        g = DoseGrid(edges, edges, z, a, np.ones_like(a))
        normal = observe("bands", g)
        self.assertEqual(normal.voxel.size, 17 * 17 * 6)
        self.assertEqual(normal.profiles.shape, (4, 17))
        self.assertEqual(np.sum(normal.voxel == 0), 1)
        self.assertTrue(np.all(normal.profiles == 1))
        # A hot pixel outside the sampled depths cannot redefine the mask.
        a[0, 0, 0] = 1e9
        picket = observe("picket", g)
        self.assertEqual(picket.voxel.size, 17 * 5 * 6)
        self.assertEqual(picket.voxel.max(), 1)
        self.assertEqual(np.sum(picket.voxel == 0), 1)

    @staticmethod
    def sample(v):
        return Observation(np.array(v), np.array([1.0, 1.0]), np.array([0.0, 5.0]), np.array([v]))

    def test_empirical_and_reported_noise(self):
        items = [self.sample([1.0, 3.0]), self.sample([3.0, 1.0])]
        m = noise_metrics(items)
        self.assertAlmostEqual(m["empirical_pct"], 100 / np.sqrt(2))
        self.assertAlmostEqual(m["reported_pct"], 50)
        self.assertAlmostEqual(m["mean_cv_pct"], 0)
        mean, se = profile_stats(items)
        np.testing.assert_allclose(mean, [[2.0, 2.0]])
        np.testing.assert_allclose(se, [[1.0, 1.0]])
        v = compare_profiles((2 * mean, se), (mean, se))
        self.assertAlmostEqual(v["noise_pct"], 100 / np.sqrt(2))
        self.assertAlmostEqual(v["difference_pct"], 100)

    def test_slope_and_reference_selection(self):
        design = Design(pattern="sweep", repeats=2)
        data = {}
        for c in design.cases():
            delta = (-1 if c.repeat == 1 else 1) * np.sqrt(design.budget / c.budget)
            data[c.tag] = self.sample([10 + delta, 10 - delta])
        result = analyse(design, data)
        self.assertAlmostEqual(result["slopes"][0]["slope"], -0.5)
        self.assertEqual({r["reference_states"] for r in result["temporal"]}, {48})
        self.assertEqual(len(result["temporal"]), 3)
        self.assertTrue(all(r["difference_pct"] == 0 for r in result["temporal"]))
        data.pop(next(iter(data)))
        with self.assertRaisesRegex(ValueError, "replicate"):
            analyse(design, data)


class StudyFiles(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = Path(work.name) / "output with spaces"
        self.design = Design(pattern="picket", budget=60000, repeats=2)

    def test_preview_replay_and_tampered_table(self):
        with patch("dosimetry.head.study_io.executable", side_effect=AssertionError):
            t = execute(self.path, self.design, plots=False)
            self.assertEqual(verify(self.path), t)
        self.assertFalse((self.path / "runs").exists())
        csv = self.path / "geometry.csv"
        csv.write_text(csv.read_text().replace("picket", "other"))
        with self.assertRaisesRegex(ValueError, "geometry"):
            verify(self.path)

    def test_no_overwrite_or_mixed_results(self):
        execute(self.path, self.design, plots=False)
        with self.assertRaisesRegex(ValueError, "exists"):
            execute(self.path, self.design)
        with self.assertRaisesRegex(ValueError, "design changed"):
            execute(self.path, Design(), run=True, resume=True)
        with self.assertRaisesRegex(ValueError, "workers"):
            execute(self.path, self.design, workers=0)

    def test_failed_simulation_is_not_a_checkpoint(self):
        with (
            patch("dosimetry.head.study_io.engine_id", return_value={"engine": "mock"}),
            patch("dosimetry.head.study_io.run_series", side_effect=RuntimeError("interrupted")),
        ):
            with self.assertRaisesRegex(RuntimeError, "interrupted"):
                execute(self.path, self.design, run=True)
        self.assertEqual(list((self.path / "runs").iterdir()), [])
        self.assertEqual(len(list((self.path / "failed").glob("*/schedule.json"))), 1)
        self.assertFalse((self.path / "summary.json").exists())
        with patch("dosimetry.head.study_io.engine_id", return_value={"engine": "changed"}):
            with self.assertRaisesRegex(ValueError, "engine"):
                execute(self.path, self.design, run=True, resume=True)

    @unittest.skipUnless(os.getenv("DOSIMETRY_TEST_EGS") == "1", "requires native egs_app")
    def test_real_egs_resume_and_corruption(self):
        execute(self.path, self.design, plots=False)
        t = execute(self.path, self.design, run=True, resume=True, workers=4, plots=False)
        self.assertEqual(t["temporal"], [])
        self.assertEqual(len(t["history"]), 3)
        self.assertEqual(verify(self.path), t)
        with patch("dosimetry.head.study_io.run_series", side_effect=AssertionError):
            self.assertEqual(execute(self.path, self.design, run=True, resume=True, plots=False), t)
        schedule_file = self.path / "runs" / self.design.cases()[0].tag / "schedule.json"
        meta = json.loads(schedule_file.read_text())
        meta["seed"] += 1
        schedule_file.write_text(json.dumps(meta))
        with self.assertRaisesRegex(ValueError, "Schedule"):
            verify(self.path)


class ViewerLaunch(unittest.TestCase):
    def test_synthetic_viewer_inputs(self):
        import csv
        import runpy
        import subprocess
        import sys

        here = Path(__file__).resolve().parents[1]
        review = runpy.run_path(str(here / "tools/linac-viewer/review.py"))
        for name, n, mu in (("sweep", 301, 120), ("bands", 301, 120), ("picket", 351, 100)):

            def capture(args, env):
                self.assertEqual(Path(args[1]).name, "machine.xml")
                self.assertTrue(Path(args[1]).is_file())
                self.assertEqual(Path(args[2]).name, "delivery.csv")
                with Path(args[2]).open() as f:
                    rows = list(csv.reader(f))[1:]
                self.assertEqual(len(rows), n)
                self.assertEqual(float(rows[-1][1]), mu)
                self.assertEqual(env["QT_QPA_PLATFORM"], "offscreen")
                self.assertIn("--frame", args)
                return subprocess.CompletedProcess(args, 0)

            with (
                patch("subprocess.run", side_effect=capture) as run,
                patch.object(sys, "path", sys.path.copy()),
                patch.dict(os.environ, QT_QPA_PLATFORM="offscreen"),
            ):
                self.assertEqual(
                    review["main"](["--motion", name, "--viewer", "viewer", "--snapshot", "test.png"]), 0
                )
                run.assert_called_once()
