import unittest, tempfile, os, json
from pathlib import Path
from unittest.mock import patch
import numpy as np
from dosimetry.benchmark import generate
from dosimetry.spectrum import histogram, write_spectrum
from dosimetry.dose import DoseGrid
from dosimetry.statistics import detector, summary
from dosimetry.runner import run_deck

class V03Tests(unittest.TestCase):
    def test_spectrum(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'s.csv'; p.write_text('E_low_MeV,E_high_MeV,central_counts\n0,.05,0\n.05,.5,2\n.5,1,6\n1,2,0\n')
            e,w=histogram(p); np.testing.assert_allclose(e,[.05,.5,1]); np.testing.assert_allclose(w,[.25,.75]); f=write_spectrum(Path(t)/'s.spectrum',e,w).read_text().splitlines(); self.assertEqual(len(f[1]),30); self.assertEqual(int(f[1][:10]),2); self.assertEqual(float(f[2][20:]),.25)
            deck=generate(t,spectrum_csv=p,split=4,howfarless=True); l=deck.read_text().splitlines(); self.assertEqual(l[15].split(',')[0],'1'); self.assertTrue(Path(l[16]).exists()); self.assertEqual(l[17].split(', ')[14:16],['4','1'])
    def test_low_bin_rejected(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'s.csv'; p.write_text('E_low_MeV,E_high_MeV,central_counts\n0,.05,3\n.05,.5,2\n'); self.assertRaises(ValueError,histogram,p)
    def test_detector(self):
        g=DoseGrid(np.array([-1,0,2.]),np.array([-1,1.]),np.array([0,1.]),np.array([[[2.,4.]]]),np.array([[[.1,.2]]]))
        d,v,u=detector(g,x=.5,width=1.5); np.testing.assert_allclose(v,[11/3]); np.testing.assert_allclose(u,[(.2/6+.8*5/6)/(11/3)]); self.assertEqual(summary(g)['voxel_count'],2)
    def test_mock_runner(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t); work=root/'dosxyznrc'; work.mkdir(); bin=root/'bin'; bin.mkdir(); p=generate(root/'inputs',width=1,lateral=1,depth=1,dz=1,field=1)
            fake=bin/'dosxyznrc'; fake.write_text('#!/bin/sh\nprintf "1 1 1\\n-.5 .5\\n-.5 .5\\n0 1\\n1\\n0.02\\n" > "$2.3ddose"\n'); fake.chmod(0o755)
            par=bin/'egs-parallel'; par.write_text('#!/bin/sh\nwhile [ "$1" != "-c" ]; do shift; done\nshift\n$1\n'); par.chmod(0o755)
            with patch.dict(os.environ,{'EGS_HOME':t,'PATH':str(bin)+':'+os.environ['PATH']}):
                for n in [1,2]:
                    info=run_deck(p,root/f'out{n}',n); self.assertEqual(info['status'],'output_parsed_review_logs'); self.assertEqual(info['uncertainty']['median_percent'],2)
                self.assertRaises(ValueError,run_deck,p,root/'out1',1)
    def test_mock_missing_output(self):
        with tempfile.TemporaryDirectory() as t:
            root=Path(t); (root/'dosxyznrc').mkdir(); b=root/'bin'; b.mkdir(); p=generate(root/'inputs'); f=b/'dosxyznrc'; f.write_text('#!/bin/sh\nexit 0\n'); f.chmod(0o755)
            with patch.dict(os.environ,{'EGS_HOME':t,'PATH':str(b)+':'+os.environ['PATH']}):
                self.assertRaises(RuntimeError,run_deck,p,root/'out',1)
                self.assertEqual(json.loads((root/'out/run.json').read_text())['status'],'failed_or_interrupted')
