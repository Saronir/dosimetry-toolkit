"""Tests with analytic expectations independent of EGSnrc."""

import csv
import json
import os
import tempfile
import unittest
from pathlib import Path

import numpy as np

from dosimetry.dose import DoseGrid
from dosimetry.head.motion import PATTERNS, Delivery, exposure, samples, trajectory
from dosimetry.head.motion_mc import (
    combine,
    finish,
    prepare,
    reopen,
    run_series,
    schedule,
    verify_score,
    write_score,
)


class Motion(unittest.TestCase):
    def test_sweep_and_reverse(self):
        d = trajectory("sweep")
        for tips in (d.tips, d.tips[::-1]):
            current = Delivery(d.time, d.mu, tips)
            measured = exposure(current, [-50, -31, 0, 49.99, 50], [-50, 12, 50])
            np.testing.assert_allclose(measured, [[10, 10, 10, 10, 0], [10, 10, 10, 10, 0], [0] * 5])

    def test_variable_gaps_and_sampling(self):
        d = trajectory("bands")
        x = np.arange(-49.75, 50, 0.5)
        y = [-37, -12, 12, 37]
        exact = exposure(d, x, y)
        np.testing.assert_allclose(exact, np.repeat([[5], [10], [15], [20]], len(x), axis=1))
        np.testing.assert_allclose(exposure(d, x, y, samples(d, 24)), exact)
        coarse = exposure(d, x, y, samples(d, 1))
        self.assertGreater(abs(coarse - exact).max(), 90)

    def test_midpoints_at_leaf_boundaries(self):
        # At 48 steps, x = -23.75 mm coincides with two successive edges.
        # Only the left edge includes the point, in either direction of travel.
        x = np.arange(-49.75, 50, 0.5)
        y = [-37, -12, 12, 37]
        for name in ("sweep", "bands"):
            base = trajectory(name)
            for tips in (base.tips, base.tips[::-1]):
                d = Delivery(base.time, base.mu, tips)
                exact = exposure(d, x, y)
                for n in (24, 48, 96):
                    with self.subTest(pattern=name, steps=n, start=tips[0, 0, 0]):
                        np.testing.assert_allclose(exposure(d, x, y, samples(d, n)), exact)

    def test_midpoint_tie_preserves_nearby_points(self):
        d = trajectory("sweep")
        sample = list(samples(d, 48))[12]
        a, b = -33.75, -23.75
        x = [a - 1e-8, a, a + 1e-8, b - 1e-8, b, b + 1e-8]
        np.testing.assert_equal(exposure(d, x, [0], [sample]), [[0, 2.5, 2.5, 2.5, 0, 0]])

    def test_beam_off(self):
        d = trajectory("picket")
        jobs = list(samples(d, 17))
        self.assertEqual([j["interval"] for j in jobs], [0, 2, 4, 6, 8])
        np.testing.assert_allclose([j["weight"] for j in jobs], [0.1, 0.2, 0.4, 0.2, 0.1])
        for points in (None, jobs):
            np.testing.assert_equal(
                exposure(d, [-40, -30, -20, 0, 20, 40], [0], points), [[10, 0, 20, 40, 20, 10]]
            )

    def test_static_edge_and_partial_gap(self):
        d = trajectory("sweep")
        d.tips[0] = [-5, 0]
        d.tips[1] = [-5, 10]
        np.testing.assert_allclose(
            exposure(d, [-6, -5, 0, 2.5, 5, 9, 10], [0]), [[0, 120, 120, 90, 60, 12, 0]]
        )

    def test_reject_invalid(self):
        for which in ("time", "mu", "tips", "finite"):
            d = trajectory("picket")
            if which == "time":
                d.time[1] = d.time[0]
            if which == "mu":
                d.mu[2] = -1
            if which == "tips":
                d.tips[0, 0] = [1, -1]
            if which == "finite":
                d.tips[2, 5, 1] = np.nan
            with self.assertRaises(ValueError):
                list(samples(d, 5))
        for n in (0, 241, 1.5):
            with self.assertRaises(ValueError):
                list(samples(trajectory("bands"), n))

    def test_seeds_and_weights(self):
        all_seeds = []
        for pattern in PATTERNS:
            d, jobs = schedule(pattern, 240, 1901, 10000)
            all_seeds.extend(tuple(j["ranmar"]) for j in jobs)
            self.assertAlmostEqual(sum(j["weight"] for j in jobs), 1)
            self.assertAlmostEqual(sum(j["delta_mu"] for j in jobs), d.mu[-1])
        self.assertEqual(len(set(all_seeds)), 485)

    def test_combination_and_readback(self):
        def grid(v, r):
            return DoseGrid(*[np.arange(2.0) for _ in range(3)], np.array([[[v]]]), np.array([[[r]]]))

        a, b = grid(2, 0.1), grid(4, 0.2)
        g = combine([(0.25, a), (0.75, b)])
        self.assertAlmostEqual(g.dose.item(), 3.5)
        self.assertAlmostEqual(g.rel_unc.item(), np.hypot(0.05, 0.6) / 3.5)
        self.assertEqual(combine([(1, grid(0, 1))]).rel_unc.item(), 1)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "out.3ddose"
            write_score(path, g)
            with self.assertRaises(ValueError):
                verify_score(path, a)
        with self.assertRaises(ValueError):
            combine([(0.7, a)])
        with self.assertRaises(ValueError):
            combine([(-1, a), (2, b)])
        a.x += 1.0
        with self.assertRaises(ValueError):
            combine([(0.5, a), (0.5, b)])

    def test_preview(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "picket"
            d, jobs = prepare(folder, "picket", 24, 1901, 10000)
            with (folder / "delivery.csv").open() as stream:
                rows = list(csv.reader(stream))[1:]
            self.assertEqual(len(rows), 351)
            self.assertEqual(float(rows[-1][1]), 100)
            self.assertEqual(len(list(folder.glob("*/model.egsinp"))), 5)
            geometry = json.loads((folder / "geometry.json").read_text())
            self.assertEqual(geometry["exact_area_mu_mm2"], 50000)
            self.assertEqual(geometry["blocked_motion_intervals"], 4)
            (folder / "delivery.csv").write_text("changed")
            with self.assertRaisesRegex(ValueError, "playback"):
                reopen(folder)

    @unittest.skipUnless(os.getenv("DOSIMETRY_TEST_EGS") == "1", "requires egs_app")
    def test_egsnrc_dwell_sequence(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "picket"
            d, jobs = prepare(folder, "picket", 24, 1901, 10000)
            run_series(folder, d, jobs, 4)
            finish(folder)
            g = reopen(folder)
            self.assertGreater(g.dose.max(), 0)
            verify_score(folder / "combined.3ddose", g)
            path = folder / "schedule.json"
            obj = json.loads(path.read_text())
            obj["jobs"][0]["weight"] += 0.01
            path.write_text(json.dumps(obj))
            with self.assertRaisesRegex(ValueError, "Schedule"):
                reopen(folder)
