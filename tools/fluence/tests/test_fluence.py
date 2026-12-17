import unittest
import numpy as np
from compare_resolution import compare
from reconstruct_fluence import (synthetic_demo, diagnostic_maps, leaf_edges, overlap, prepare, integrate)


class TestFractional(unittest.TestCase):
    def setUp(self):
        self.d,self.m=synthetic_demo()

    def test_nominal_widths(self):
        self.assertEqual(leaf_edges(2)[-1],200)
        self.assertEqual(leaf_edges(3)[-1],110)
        self.assertEqual(len(leaf_edges(2)),61)
        self.assertEqual(len(leaf_edges(3)),61)
        self.assertEqual(np.count_nonzero(np.diff(leaf_edges(3))==2.5),32)

    def test_fractional_gap_and_area(self):
        a,s=diagnostic_maps(self.d,self.m,1,refine=True)
        self.assertAlmostEqual(s["difference"]["max_abs_pixel_mu"],4)
        self.assertAlmostEqual(s["difference"]["signed_area_integral_mu_mm2"],20)
        self.assertEqual(s["actual"]["temporal_refinement"]["max_abs_pixel_change_mu"],0)
        self.assertLess(abs(s["actual"]["spatial_conservation_error_mu_mm2"]),1e-8)
        self.assertAlmostEqual(a["actual"].max(),100)

    def test_spatial_convergence(self):
        a,s=diagnostic_maps(self.d,self.m,1)
        b,t=diagnostic_maps(self.d,self.m,.5)
        coarse=b["actual"].reshape(220,2,400,2).mean(axis=(1,3))
        np.testing.assert_allclose(a["actual"],coarse,atol=1e-10)
        self.assertAlmostEqual(t["difference"]["signed_area_integral_mu_mm2"],20)
        result=compare(a,b)
        self.assertAlmostEqual(result["difference"]["max_abs_pixel_change_mu"],0)

    def test_distinct_expected_jaws(self):
        self.d["jaw_x2_mm_expected"][:]=10
        a,s=diagnostic_maps(self.d,self.m,1)
        self.assertAlmostEqual(s["expected"]["grid_integral_mu_mm2"],35*50*100)
        self.assertAlmostEqual(s["actual"]["grid_integral_mu_mm2"],250020)

    def test_dynamic_y_jaw(self):
        # One fully open pair y=[0,2.5] and x=[0,10].
        geom=np.zeros((2,124))
        geom[:,90]=10 # pair30 right edge
        geom[:,121]=10
        geom[:,123]=[0.,2.5]
        p=leaf_edges(3)
        out,s=integrate(geom,np.array([100.]),p,np.array([0.,10.]),np.array([0.,2.5]),.125)
        self.assertAlmostEqual(out[0,0],50)
        self.assertAlmostEqual(s["aperture_area_mu_mm2"],1250)

    def test_dynamic_x_edge(self):
        g=np.zeros((2,124))
        g[:,90]=[0.,10.]
        g[:,121]=10.
        g[:,123]=2.5
        a,s=integrate(g,np.array([100.]),leaf_edges(3),np.array([0.,10.]),np.array([0.,2.5]),.25)
        self.assertAlmostEqual(a[0,0],50)
        self.assertAlmostEqual(s["grid_integral_mu_mm2"],1250)

    def test_temporal_refinement_quadratic(self):
        # Simultaneous opening along x and y: exact time-averaged area fraction = 1/3.
        g=np.zeros((2,124))
        g[:,90]=[0.,10.]
        g[:,121]=10
        g[:,123]=[0.,2.5]
        args=(g,np.array([100.]),leaf_edges(3),np.array([0.,10.]),np.array([0.,2.5]))
        coarse,_=integrate(*args,2.)
        fine,_=integrate(*args,.25)
        self.assertLess(abs(fine[0,0]-100/3),abs(coarse[0,0]-100/3))
        self.assertLess(abs(fine[0,0]-100/3),.01)

    def test_crossed_edges(self):
        for k in ("actual","expected"):
            self.d[f"mlc_{k}_mm"][:]=-1
        a,s=diagnostic_maps(self.d,self.m,1)
        self.assertEqual(a["actual"].max(),0)

    def test_hold_mu_not_dropped(self):
        self.d["beam_hold_actual"][:]=2
        a,s=diagnostic_maps(self.d,self.m,1)
        self.assertAlmostEqual(s["actual"]["positive_mu_touching_nonzero_hold"],100)
        self.assertEqual(a["actual"].max(),100)

    def test_zero_mu_motion(self):
        for k in ("actual","expected"):
            self.d[f"mu_{k}"][:]=0
            self.d[f"delta_mu_{k}"][1:]=0
        a,s=diagnostic_maps(self.d,self.m,1)
        self.assertEqual(a["actual"].max(),0)

    def test_negative_mu_rejected(self):
        self.d["mu_actual"][:]=[0,10,9]
        self.d["delta_mu_actual"][:]=[np.nan,10,-1]
        with self.assertRaisesRegex(ValueError,"decrease"):
            prepare(self.d,self.m,"actual")

    def test_nonzero_start_rejected(self):
        self.d["mu_expected"]+=2
        with self.assertRaisesRegex(ValueError,"nonzero initial"):
            prepare(self.d,self.m,"expected")

    def test_unverified_scale3_requires_opt_in(self):
        self.m.update(log_version=5.0, axis_scale_code=3)
        with self.assertRaisesRegex(ValueError,"Unknown source axis scale"):
            diagnostic_maps(self.d,self.m,1)
        a,s=diagnostic_maps(self.d,self.m,1,allow_unverified_scale3=True)
        self.assertEqual(s["axis_scale_code"],3)
        self.assertTrue(s["experimental_scale3_override"])
        self.assertFalse(s["axis_scale_verified"])
        self.assertFalse(s["axis_scale_documented"])
        self.assertTrue(any("EXPERIMENTAL" in x for x in s["warnings"]))
        self.assertAlmostEqual(s["difference"]["max_abs_pixel_mu"],4)
        self.assertIn("active_endpoint_jaw_bounds_mm",s["actual"])

    def test_other_unknown_scales_still_rejected(self):
        self.m.update(log_version=5.0, axis_scale_code=4)
        with self.assertRaisesRegex(ValueError,"Unknown source axis scale"):
            diagnostic_maps(self.d,self.m,1,allow_unverified_scale3=True)
        self.m.update(log_version=4.0, axis_scale_code=3)
        with self.assertRaisesRegex(ValueError,"Unknown source axis scale"):
            diagnostic_maps(self.d,self.m,1,allow_unverified_scale3=True)

    def test_truncated_rejected(self):
        self.m["truncated"]=True
        with self.assertRaisesRegex(ValueError,"Truncated"):
            prepare(self.d,self.m,"actual")

    def test_bad_leaf_ids_rejected(self):
        self.d["leaf_ids"]=np.arange(120)
        with self.assertRaisesRegex(ValueError,"leaf ID"):
            prepare(self.d,self.m,"actual")

    def test_overlaps(self):
        np.testing.assert_allclose(overlap(np.array([.2,1.2]),np.array([.4,.8]),np.array([0.,1.])),[[.2],[0.]])

if __name__=="__main__":
    unittest.main()
