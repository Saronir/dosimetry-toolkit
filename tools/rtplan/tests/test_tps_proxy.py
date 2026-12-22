import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pydicom

from test_full_plan import multi_fixture, PROFILE
from reconstruct_full_plan import main as full_main
from reconstruct_tps_proxy import main, proxy_beam
from reconstruct_rtplan import digest, load_npz
from parse_rtplan import read_beam


class TestTPSProxy(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.source, _, self.planfile, manifest = multi_fixture(self.root)
        self.raw = self.root/"raw"
        full_main(["--plan", str(self.planfile), "--manifest", str(manifest),
                   "--mapping", str(PROFILE), "--out", str(self.raw),
                   "--accept-experimental-mapping"])
        self.args = ["--plan", str(self.planfile), "--mapped-dir", str(self.raw),
                     "--accept-experimental-mapping"]

    def mapped(self):
        return load_npz(self.raw/"beam_0001"/"mapped_trajectory.npz")

    def test_preview_and_four_beam_readback(self):
        input_file = self.raw/"beam_0001"/"mapped_trajectory.npz"
        before = digest(input_file)
        out = self.root/"preview"
        self.assertEqual(main(self.args+["--out", str(out)]), 0)
        summary = json.loads((out/"tps_proxy_summary.json").read_text())
        self.assertFalse(summary["dicom_written"])
        self.assertEqual(summary["total_control_points"], 16)
        self.assertEqual(summary["raw_total_snapshots"], 24)
        self.assertEqual(digest(input_file), before)
        self.assertFalse(list(out.glob("*.dcm")))
        with self.assertRaises(SystemExit):
            main(self.args+["--out", str(self.root/"blocked"), "--write-dicom"])
        dest = self.root/"dicom"
        self.assertEqual(main(self.args+["--out", str(dest), "--write-dicom",
                         "--confirm-isolated-phantom-research"]), 0)
        ds = pydicom.dcmread(dest/"RP_RESEARCH_TPS_PROXY_expected.dcm")
        self.assertEqual(ds.ApprovalStatus, "UNAPPROVED")
        self.assertEqual(ds.RTPlanLabel, "LOG_E_TPS_PROXY")
        self.assertEqual(ds.OperatorsName, "")
        self.assertNotEqual(ds.SOPInstanceUID, self.source.SOPInstanceUID)
        for b in ds.BeamSequence:
            self.assertEqual(len(b.ControlPointSequence), 4)
            self.assertEqual([cp.GantryRotationDirection for cp in b.ControlPointSequence],
                             ["CW", "CW", "CW", "NONE"])
        result = json.loads((dest/"tps_proxy_summary.json").read_text())
        self.assertTrue(result["roundtrip"]["numeric_roundtrip_passed"])
        self.assertFalse(result["backend_compatibility_verified"])
        self.assertEqual(digest(input_file), before)

    def test_startup_and_final_plateau_cw_cc(self):
        # Synthetic wrapped arcs with a reverse start and a tiny opposing
        # first irradiating interval, as observed in the rejected plan.
        plan, _ = read_beam(self.source, 1, 1)
        m = self.mapped()
        original_n = len(m["snapshot"])
        for sign in (1, -1):
            p = dict(plan)
            p["gantry_deg"] = (359 + sign * np.array([0., 20., 40., 60.])) % 360
            p["gantry_direction"] = np.array(["CW" if sign==1 else "CC"]*3+["NONE"])
            q = {k: v[np.minimum(np.arange(9), original_n-1)].copy()
                 if v.ndim and v.shape[0]==original_n else v.copy() for k,v in m.items()}
            q["snapshot"] = np.arange(9)
            q["cumulative_mu_expected"] = np.array([0,0,0,.001,20,40,60,60,60.])
            q["gantry_deg_expected"] = (359 + sign * np.array([0.,.01,.01,0.,20,40,60,60.02,60.02])) % 360
            result, report = proxy_beam(p, q, "expected")
            self.assertEqual(report["start_raw_index"], 2)
            self.assertEqual(report["end_raw_index"], 6)
            self.assertEqual(report["raw_opposite_direction_positive_mu_intervals"], 1)
            self.assertAlmostEqual(report["raw_opposite_direction_positive_mu"], .001)
            self.assertAlmostEqual(result["cumulative_mu_expected"][-1], 60)
            self.assertEqual(len(result["snapshot"]), 4)

    def test_reject_reversed_proxy_and_ambiguous_interior_plateau(self):
        plan, _ = read_beam(self.source, 1, 1)
        m = self.mapped()
        m["gantry_deg_expected"][3] = (float(m["gantry_deg_expected"][0]) - 1) % 360
        with self.assertRaisesRegex(ValueError, "stationary/opposite"):
            proxy_beam(plan, m, "expected")
        m = self.mapped()
        m["cumulative_mu_expected"][1:3] = (m["cumulative_mu_expected"][-1] *
                                                plan["normalized_meterset"][1])
        # ensure the first target is exactly on an internal plateau
        with self.assertRaisesRegex(ValueError, "Ambiguous interior"):
            proxy_beam(plan, m, "expected")

    def test_source_hash_guard_and_hold_gate(self):
        m = self.mapped()
        m["beam_hold_actual"][3] = 1
        np.savez_compressed(self.raw/"beam_0001"/"mapped_trajectory.npz", **m)
        with self.assertRaises(SystemExit):
            main(self.args+["--out", str(self.root/"hold"), "--kind", "actual", "--write-dicom",
                            "--confirm-isolated-phantom-research"])
        self.assertFalse((self.root/"hold").exists())
        self.planfile.write_bytes(self.planfile.read_bytes()+b"changed")
        with self.assertRaises(SystemExit):
            main(self.args+["--out", str(self.root/"hash")])
        self.assertFalse((self.root/"hash").exists())

if __name__ == "__main__":
    unittest.main()
