import tempfile, unittest
from pathlib import Path
import numpy as np
from dosimetry.dose import read_3ddose
from dosimetry.benchmark import generate

class DoseTests(unittest.TestCase):
    def test_order_and_coordinates(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'test.3ddose'
            p.write_text('2 3 2\n-1 0 1\n-2 -1 0 1\n0 2 5\n'+' '.join(map(str,range(12)))+'\n'+'0.01 '*12)
            g=read_3ddose(p)
            self.assertEqual(g.dose.shape,(2,3,2)); self.assertEqual(g.dose[1,2,1],11)
            np.testing.assert_allclose(g.depth_curve(.5,.5)[1],[5,11]); np.testing.assert_allclose(g.depth_curve(.5,.5)[0],[1,3.5])
            np.testing.assert_allclose(g.profile(3, 'y',.5)[1],[7,9,11])
            self.assertRaises(ValueError,g.voxel,'x',3)
    def test_bad_file(self):
        with tempfile.TemporaryDirectory() as t:
            p=Path(t)/'test.3ddose'; p.write_text('1 1 1\n0 1\n0 1\n0 1\n1\n')
            self.assertRaises(ValueError,read_3ddose,p)
            p.write_text('1 1 1\n0 1\n0 1\n0 1\n1\n0.1\n2')
            self.assertRaises(ValueError,read_3ddose,p)
    def test_deck(self):
        with tempfile.TemporaryDirectory() as t:
            p=generate(t); s=p.read_text().splitlines()
            self.assertEqual(s[11:14],['','','']); self.assertTrue(s[14].startswith('0, 0,'))
            p=generate(t,source='point'); self.assertTrue(p.read_text().splitlines()[14].startswith('0, 3,'))
            self.assertRaises(ValueError,generate,t,width=30.1)
