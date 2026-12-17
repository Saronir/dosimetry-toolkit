"""Offline tests of exporter. The real binary smoke test is in README."""
from pathlib import Path
import csv
import json
import tempfile
import unittest
from types import SimpleNamespace as Obj

import numpy as np
import parse_trajectory as t

def axis(a,e=None):
    a=np.asarray(a,float)
    return Obj(actual=a,expected=np.asarray(a if e is None else e,float))

def fixture(mu=(0,1,1,3)):
    n=len(mu)
    zero=axis(np.zeros(n))
    gantry=axis([359,0,1,2],[0,0,0,0])
    hold=axis([0,0,2,0],[0,0,0,0])
    leaf1=axis([1,1,1,1.1],[1,1,1,1])
    leaf2=axis([2,2,2,2],[2,2,2,2])
    ad=Obj(gantry=gantry,collimator=zero,mu=axis(mu),beam_hold=hold,control_point=zero,
           jaws=Obj(x1=zero,x2=zero,y1=zero,y2=zero),
           couch=Obj(vert=zero,long=zero,latl=zero,rotn=zero,pitch=None,roll=None),
           carriage_A=zero,carriage_B=zero,
           mlc=Obj(leaf_axes={2:leaf2,1:leaf1}))
    h=Obj(header="VOSTL",version=2.1,num_snapshots=n,sampling_interval=20,
          num_mlc_leaves=2,axis_scale=1,mlc_model=2,is_truncated=0,
          num_subbeams=0,axis_enum=[0,50],samples_per_axis=[1,4],
          patient_id="DO_NOT_EXPORT")
    return Obj(header=h,axis_data=ad,subbeams=Obj(subbeams=[]))

class Test(unittest.TestCase):
    def test_raw_snapshot_preservation(self):
        a,m=t.extract(fixture())
        self.assertEqual(a["mlc_actual_mm"].shape,(4,2))
        self.assertEqual(a["mlc_actual_mm"][0,0],10)
        np.testing.assert_array_equal(a["leaf_ids"],[1,2])
        np.testing.assert_allclose(a["time_s"],[0,.02,.04,.06])
        np.testing.assert_equal(a["delta_mu_actual"],[np.nan,1,0,2])
        np.testing.assert_equal(a["beam_hold_actual"],[0,0,2,0])
        np.testing.assert_equal(a["positive_mu_interval"],[False,True,False,True])
        np.testing.assert_equal(a["positive_mu_with_nonzero_hold_endpoint"],[False,False,False,True])
        np.testing.assert_allclose(a["gantry_deg_error"],[-1,0,1,2])
        self.assertEqual(m["sum_positive_mu_with_nonzero_hold_endpoint"],2)

    def test_weighted_metrics(self):
        a,m=t.extract(fixture())
        first=list(t.leaf_metrics(a))[0]
        self.assertAlmostEqual(first["rms_error_mm"],.5)
        self.assertAlmostEqual(first["endpoint_mu_weighted_rms_mm"],(2/3)**.5)

    def test_mu_reset_preserved_and_flagged(self):
        a,m=t.extract(fixture((0,1,.5,2)))
        self.assertEqual(m["negative_actual_mu_intervals"],1)
        self.assertEqual(a["delta_mu_actual"][2],-.5)
        self.assertIsNone(list(t.leaf_metrics(a))[0]["endpoint_mu_weighted_rms_mm"])
        with self.assertRaisesRegex(ValueError,"nonmonotonic"):
            t.compute_fluence(None,a,m,1.0)

    def test_shape_check(self):
        log=fixture()
        log.axis_data.gantry.actual=np.array([1,2])
        with self.assertRaisesRegex(ValueError,"expected 4 snapshots"):
            t.extract(log)

    def test_export_roundtrip_and_privacy_metadata(self):
        with tempfile.TemporaryDirectory() as root:
            out=Path(root)/"results"
            t.export(fixture(),out,wide_csv=True,make_plots=False)
            a=np.load(out/"trajectory.npz",allow_pickle=False)
            try:
                self.assertEqual(a["mlc_actual_mm"].shape,(4,2))
                self.assertEqual(a["mu_actual"][-1],3)
            finally:
                a.close()
            summary=(out/"summary.json").read_text()
            self.assertNotIn("DO_NOT_EXPORT",summary)
            self.assertEqual(json.loads(summary)["snapshot_count"],4)
            with (out/"snapshots.csv").open() as f:
                rows=list(csv.DictReader(f))
            self.assertEqual(rows[0]["delta_mu_actual"],"")
            self.assertEqual(rows[-1]["delta_mu_actual"],"2.0")
            self.assertTrue((out/"mlc_snapshots.csv").is_file())
            with self.assertRaises(FileExistsError):
                t.export(fixture(),out,make_plots=False)

    def test_truncated_header(self):
        log=fixture()
        log.header.is_truncated=1
        a,m=t.extract(log)
        self.assertTrue(m["truncated"])
        with self.assertRaisesRegex(ValueError,"Truncation"):
            t.compute_fluence(log,a,m,1)

if __name__=="__main__":
    unittest.main()
