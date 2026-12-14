import tempfile
import unittest
from pathlib import Path
import numpy as np
from dosimetry.materials import mu,mu_en,MEV_PER_G_TO_GY
from dosimetry.depth import analytical,DepthKerma
from dosimetry.phase_space import DTYPE, Diagnostics,read_projected,Rays
from dosimetry.profiles import Profiles

class Tests(unittest.TestCase):
    def test_nist(self):
        self.assertAlmostEqual(float(mu(2)),.04942)
        self.assertAlmostEqual(float(mu_en(2)),.02608)
        with self.assertRaises(ValueError): mu(25)
    def test_mono(self):
        d=np.array([0.,10.,20.]); q=analytical(d,[2],[1]); np.testing.assert_allclose(q['relative_kerma'],np.exp(-.04942*d)); np.testing.assert_allclose(q['mean_energy_MeV'],2)
        self.assertAlmostEqual(q['kerma_Gy'][0],2*.02608*MEV_PER_G_TO_GY,places=20)
    def test_point(self):
        d=np.array([0.,10.]); q=analytical(d,[2],[1],ssd=100); np.testing.assert_allclose(q['relative_kerma'],np.exp(-.04942*d)*(100/(100+d))**2)
    def test_hardening(self):
        q=analytical([0,10,20],[.5,4],[.5,.5]); self.assertTrue(np.all(np.diff(q['mean_energy_MeV'])>0))
    def test_oblique_depth(self):
        w=.8; tx=.75; r=Rays(np.array([2.]),np.array([0.]),np.array([0.]),np.array([tx]),np.array([0.]),np.array([w])); k=DepthKerma([0,1],2); k.add(r); q=k.result(); np.testing.assert_allclose(q['relative_kerma'],np.exp(-.04942*np.array([0,1])/w)); self.assertAlmostEqual(q['scalar_fluence_cm2'][0],1/w/16)
        k=DepthKerma([0,1],.5); k.add(r); self.assertEqual(k.count[1],0)
    def test_reader_and_gate(self):
        r=np.zeros(4,dtype=DTYPE); r['type']=[1,1,-1,5]; r['E']=[-2,1,3,1]; r['z']=27; r['u'][1]=.1
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'test.IAEAphsp'; r.tofile(f); diag=Diagnostics(); rr=list(read_projected(f,100,diag,2)); self.assertEqual(diag.records,4); self.assertEqual(diag.new_history_flags,1); self.assertEqual(diag.forward_photons,2); self.assertEqual(diag.type_counts,{1:3,5:1}); self.assertAlmostEqual(rr[0].x[1],73*.1/np.sqrt(.99),places=6)
            p=Profiles(np.arange(-10.,11.),.5,1,[5,9]); p.add(rr[0]); q=p.result(min_counts=2); self.assertEqual(q['counts'].sum(),2); self.assertFalse(q['gate'].any()); self.assertGreater(q['kerma_Gy'].sum(),0)
    def test_aperture(self):
        r=Rays(*map(np.array,([2.],[2.],[0.],[0.],[0.],[1.]))); k=DepthKerma([0,1],3,field=2); k.add(r); self.assertEqual(k.count.sum(),0)

if __name__=='__main__': unittest.main()
