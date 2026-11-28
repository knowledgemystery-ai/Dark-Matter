from fractions import Fraction
import unittest

import numpy as np

from fd_portal_entropy_minimum_slew_certificate import AREA_MULTIPLIER,solve


class TestMinimumFiniteSlew(unittest.TestCase):
    def test_exact_two_controls_known_single_affine_boundary(self):
        h=np.diag([-1.,-.5])
        r=np.asarray([np.diag([1.1,.1]),np.diag([.2,.2])])
        free=.27272728
        z=solve(h,r,[1.,1.],[free,0],free)
        u,v=Fraction(1.1),Fraction(.2)
        required=u+v-1
        area=Fraction(free)*AREA_MULTIPLIER
        a=(required-v*area)/(u-v)
        truth=2*(2*a-area)
        lo,hi=z['slew_interval']
        self.assertLessEqual(Fraction(lo),truth)
        self.assertGreaterEqual(Fraction(hi),truth)
        self.assertLess(hi-lo,.001)
        self.assertGreater(z['rational_primal_determinant'],0.)

    def test_forged_anchor_refused_before_any_solve(self):
        h=-np.eye(2)
        r=np.asarray([np.eye(2),np.eye(2)])
        with self.assertRaisesRegex(ArithmeticError,'Frozen'):
            solve(h,r,[1.,1.],[0.,0.],.25)


if __name__=='__main__':
    unittest.main()
