from fractions import Fraction as F
import json
from pathlib import Path
import unittest

import numpy as np

from fd_portal_entropy_joint_matrix_margin import run,solve

D=Path(__file__).parent/'results'


class TestJointExactMargin(unittest.TestCase):
    def test_known_two_views_one_exact_bottleneck(self):
        h=[np.diag([-1.,-1.]),np.diag([-.95,-1.])]
        r=np.asarray([[np.diag([.2,.1])]*2]*2)
        z=solve(h,r,[1.,1.],F(1),[.2,.2])
        truth=F(.95)-F(.2)
        lo,hi=map(F,z['shared_margin_interval'])
        self.assertLess(lo,truth)
        self.assertGreater(hi,truth)
        self.assertLess(hi-lo,F(1,10**8))
        self.assertTrue(all(d>0 for d in z['both_strict_determinants']))

    def test_exact_archived_recipe(self):
        b=json.loads((D/'fd-portal-entropy-joint-matrix-margin-2026-11-28.json').read_bytes())
        self.assertEqual(b,run(D))
        self.assertGreater(b['shared_margin_interval'][0],1.6e-6)
        self.assertGreater(b['shared_margin_interval'][0],b['observed_form_pair_distance_spectral'])
        self.assertLess(b['actual_area'],b['common_area_ceiling'])


if __name__=='__main__':
    unittest.main()
