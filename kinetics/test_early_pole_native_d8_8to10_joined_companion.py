from fractions import Fraction
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_d8_8to10_joined_companion import bounds


class TestNewApertureCompanion(unittest.TestCase):
    def test_outward_number_neutrality_on_equal_meshes(self):
        # Three toy moments, each with two exact panel rows.
        p=np.array([[[2.,1.,1.]]*3]*2)
        q=bounds(p,p,Fraction(1))
        self.assertEqual([x['net_sign'] for x in q],[0,0,0])
        self.assertTrue(all(lo<1<hi for lo,hi in [x['neutral_n_bounds'] for x in q]))

    def test_independent_extrema_preserve_uncertainty(self):
        p=np.array([[[2.,1.,1.]]*3]*2)
        q=np.array([[[2.,.8,1.2]]*3]*2)
        z=bounds(p,q,Fraction(9,10))
        self.assertEqual([x['net_sign'] for x in z],[0,0,0])
        self.assertTrue(all(a<0<b for a,b in [x['held_net_bounds'] for x in z]))


if __name__=='__main__':
    unittest.main()
