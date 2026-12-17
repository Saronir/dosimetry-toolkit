import unittest
import numpy as np
from pathlib import Path
import sys
from reconstruct_delivery import demo,prepare,segments,interpolate_states,sample_states,fluence_segment
from inspect_aperture import locate_time

class TestDelivery(unittest.TestCase):
    def setUp(self):
        self.d,self.m=demo()

    def test_intervals_and_mu(self):
        a,s=prepare(self.d,self.m)
        self.assertEqual(s["snapshot_count"],7)
        self.assertEqual(s["interval_count"],6)
        self.assertEqual(s["segment_count"],3)
        self.assertEqual(a["interval_mu_actual"][2],0)
        self.assertAlmostEqual(a["interval_probability_actual"].sum(),1)
        self.assertAlmostEqual(sum(r["mu_actual"] for r in segments(a)),4)
        self.assertAlmostEqual(sum(r["mu_expected"] for r in segments(a)),4)

    def test_circular_interpolation(self):
        a,s=prepare(self.d,self.m)
        q=interpolate_states(a,np.array([1]),np.array([.5]),"actual")
        self.assertAlmostEqual(q["gantry_deg"][0],359.5)
        q=interpolate_states(a,np.array([2]),np.array([.5]),"actual")
        self.assertAlmostEqual(q["gantry_deg"][0],.5)
        self.assertAlmostEqual(q["gantry_deg_unwrapped"][0],360.5)

    def test_zero_mu_motion_preserved(self):
        a,s=prepare(self.d,self.m)
        q=interpolate_states(a,np.array([2]),np.array([.5]),"actual")
        self.assertTrue(q["hold_touch"][0])
        self.assertEqual(q["interval_id"][0],2)
        self.assertEqual(a["interval_probability_actual"][2],0)

    def test_sampling_weight_distribution(self):
        a,s=prepare(self.d,self.m)
        q=sample_states(a,50000,"actual",seed=27)
        observed=np.bincount(q["interval_id"],minlength=6)/50000
        np.testing.assert_allclose(observed,a["interval_probability_actual"],atol=.008)
        self.assertNotIn(2,q["interval_id"])
        self.assertAlmostEqual(q["state_weight_mu"].sum(),4)
        self.assertTrue(np.all((q["fraction"]>=0)&(q["fraction"]<1)))

    def test_sampling_reproducibility_and_segment(self):
        a,s=prepare(self.d,self.m)
        q=sample_states(a,100,"actual",42,segment_id=1)
        r=sample_states(a,100,"actual",42,segment_id=1)
        np.testing.assert_array_equal(q["fraction"],r["fraction"])
        np.testing.assert_array_equal(q["interval_id"],np.full(100,3))
        self.assertAlmostEqual(q["state_weight_mu"].sum(),.8)

    def test_same_reference_grouping(self):
        self.d["control_point_actual"][:]=99
        a,s=prepare(self.d,self.m)
        np.testing.assert_array_equal(a["interval_segment_id"],[0,0,1,1,2,2])
        self.assertEqual(s["cp_grouping"]["actual_expected_raw_cp_start_mismatch_intervals"],6)

    def test_fractional_repeated_cp(self):
        self.d["control_point_expected"][:]=[0,.2,1.1,1.5,0,.2,0]
        a,s=prepare(self.d,self.m)
        np.testing.assert_array_equal(a["interval_segment_id"],[0,0,1,1,2,2])
        self.assertTrue(any("Fractional" in w for w in s["warnings"]))
        self.assertTrue(any("decreases" in w for w in s["warnings"]))
        _,r=prepare(self.d,self.m,"exact")
        self.assertEqual(r["segment_count"],6)

    def test_ambiguous_angle_refused(self):
        self.d["gantry_deg_actual"][1]=178
        a,s=prepare(self.d,self.m)
        self.assertGreater(s["actual"]["positive_mu_in_ambiguous_angle_intervals"],0)
        with self.assertRaisesRegex(ValueError,"ambiguity"):
            sample_states(a,10,"actual")

    def test_scale3_gated(self):
        self.m.update(axis_scale_code=3,log_version=5.0)
        with self.assertRaises(ValueError):prepare(self.d,self.m)
        a,s=prepare(self.d,self.m,allow_unverified_scale3=True)
        self.assertTrue(s["experimental_scale3_override"])
        self.assertFalse(s["axis_scale_verified"])
        self.m["log_version"]=4
        with self.assertRaises(ValueError):prepare(self.d,self.m,allow_unverified_scale3=True)

    def test_mu_reset_fails(self):
        self.d["mu_actual"][-1]=2
        self.d["delta_mu_actual"][-1]=-1
        with self.assertRaisesRegex(ValueError,"decrease"):prepare(self.d,self.m)

    def test_nonzero_initial_mu_fails(self):
        self.d["mu_actual"]+=1
        with self.assertRaisesRegex(ValueError,"initial MU"):prepare(self.d,self.m)

    def test_bad_delta_fails(self):
        self.d["delta_mu_actual"][1]=0
        with self.assertRaisesRegex(ValueError,"inconsistent"):prepare(self.d,self.m)

    def test_empty_delivery_playback_only(self):
        self.d["mu_actual"][:]=0
        self.d["delta_mu_actual"][1:]=0
        a,s=prepare(self.d,self.m)
        self.assertEqual(s["actual"]["positive_mu"],0)
        with self.assertRaisesRegex(ValueError,"No positive MU"):sample_states(a,5,"actual")

    def test_geometry_and_time(self):
        a,s=prepare(self.d,self.m)
        q=interpolate_states(a,np.array([0]),np.array([0.]),"actual")
        self.assertAlmostEqual(q["aperture_open_area_mm2"][0],50*(12.04+20))
        self.assertEqual(locate_time(a,.12),(5,1.))
        i,f=locate_time(a,.03)
        self.assertEqual(i,1);self.assertAlmostEqual(f,.5)

    def test_segment_fluence_sum(self):
        a,s=prepare(self.d,self.m)
        sibling=Path(__file__).resolve().parents[2]/"fluence"
        if sibling.is_dir(): sys.path.insert(0,str(sibling))
        try: import reconstruct_fluence as rf
        except ImportError: self.skipTest("Optional fluence v0.2 dependency unavailable")
        full,stats=rf.diagnostic_maps(self.d,self.m,1,.25)
        summed={k:np.zeros_like(full[k]) for k in ("actual","expected","difference")}
        for r in segments(a):
            v,info=fluence_segment(self.d,self.m,a,r["segment_id"],1,.25,False)
            for k in summed: summed[k]+=v[k]
        for k in summed: np.testing.assert_allclose(summed[k],full[k],rtol=1e-12,atol=1e-12)

if __name__=="__main__":
    unittest.main()
