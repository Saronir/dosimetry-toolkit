import unittest
import numpy as np
from animate_delivery import frame_schedule, demo_delivery, rect_vertices, plot_limits
from reconstruct_delivery import interpolate_states

class TestAnimation(unittest.TestCase):
    def test_frame_schedule(self):
        t=np.array([0.,.02,.04,.06])
        v,i,f=frame_schedule(t,0,.06,1,50)
        np.testing.assert_allclose(v,[0,.02,.04,.06])
        np.testing.assert_array_equal(i,[0,1,2,2])
        np.testing.assert_allclose(f,[0,0,0,1])
    def test_speed_and_terminal_frame(self):
        t=np.linspace(0,113,5651)
        v,i,f=frame_schedule(t,0,113,4,30)
        self.assertEqual(len(v),849)
        self.assertEqual(v[-1],113)
        self.assertTrue(np.all((f>=0)&(f<=1)))
    def test_range_and_speed_validation(self):
        t=np.array([0.,1.])
        for start,end,speed,fps in ((0,2,1,30),(1,0,1,30),(0,1,0,30),(0,1,1,0)):
            with self.assertRaises(ValueError):frame_schedule(t,start,end,speed,fps)
        with self.assertRaises(ValueError):frame_schedule(t,0,1,.000001,30)
    def test_demo_wrap_and_hold(self):
        a=demo_delivery()
        self.assertEqual(len(a["time_s"]),301)
        self.assertAlmostEqual(a["interval_mu_actual"].sum(),120)
        self.assertAlmostEqual(a["gantry_deg_unwrapped_actual"][-1],402)
        self.assertGreater(np.sum(a["interval_mu_actual"]==0),0)
        t,i,f=frame_schedule(a["time_s"],0,6,2,24)
        state=interpolate_states(a,i,f,"actual")
        self.assertEqual(state["mlc_mm"].shape,(73,120))
        self.assertAlmostEqual(state["mu"][-1],120)
        self.assertAlmostEqual(state["gantry_deg"][-1],42)
        self.assertTrue(np.all(np.isfinite(state["aperture_open_area_mm2"])))
    def test_closed_or_inverted_rectangle(self):
        r=rect_vertices(np.array([1.,4.]),np.array([2.,3.]),0.,1.)
        self.assertEqual(r.shape,(2,4,2))
        self.assertEqual(r[1,:,0].max()-r[1,:,0].min(),0.)
    def test_plot_crop(self):
        a=demo_delivery()
        states={k:interpolate_states(a,np.array([0,10]),np.array([0.,.5]),k) for k in ("actual","expected")}
        lo,hi,b,t=plot_limits(a,states)
        self.assertLess(lo,hi);self.assertLess(b,t)
        self.assertEqual(plot_limits(a,states,True),(-200.,200.,-110.,110.))

if __name__=="__main__": unittest.main()
