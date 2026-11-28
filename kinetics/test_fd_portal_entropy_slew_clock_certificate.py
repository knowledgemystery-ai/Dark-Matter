from fractions import Fraction
import unittest

import numpy as np

from fd_portal_entropy_slew_clock_exact_certificate import solve
from fd_portal_entropy_slew_exact_guard import intervals


class TestSlewClock(unittest.TestCase):
    def test_uniform_then_flexible(self):
        h=np.diag([-1.,-.5])
        r=np.asarray([np.diag([1.1,.1]),np.diag([.2,.2])])
        v=[solve(h,r,[1.,1.],k) for k in (0.,.25,4.)]
        for a,b in zip(v[:-1],v[1:],strict=True):
            self.assertGreater(a['exact_binary_input_clock_interval'][0],b['exact_binary_input_clock_interval'][1])
        self.assertEqual(v[0]['strict_feasible_suppression'][0],v[0]['strict_feasible_suppression'][1])
        truth=(Fraction(1.1)+Fraction(.2)-1)/Fraction(1.1)
        self.assertLess(Fraction(v[-1]['exact_binary_input_clock_interval'][0]),truth)
        self.assertGreater(Fraction(v[-1]['exact_binary_input_clock_interval'][1]),truth)
        self.assertTrue(all(v0['contraction_eigenvalue']<0 for v0 in v))

    def test_reject_invalid_positive_excess(self):
        h=-np.eye(2)
        with self.assertRaisesRegex(ArithmeticError,'positive excess'):
            solve(h,np.array([np.eye(2),-np.eye(2)]),[1,1],.1)

    def test_rational_primal_must_not_accept_tiny_exact_slew_violation(self):
        h=-np.eye(2)
        r=np.asarray([np.diag([1.1,.1]),np.diag([.2,.2])])
        with self.assertRaisesRegex(ArithmeticError,'finite-difference'):
            intervals(h,r,[1.,1.],[.4,.4000000000000001],[[1.,0.]],[1.],[0.,0.],0.)


if __name__=='__main__':
    unittest.main()
