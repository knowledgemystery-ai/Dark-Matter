"""Domain regressions for the collisionless pressure bracket; no evolution."""
import unittest
import warnings
import numpy as np
from frw_two_moment_pressure_bounds_reference import k, p3, pressure_bracket


class PressureDomainTests(unittest.TestCase):
    def test_empty_shell_is_zero(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            actual=pressure_bracket([0.,1.,2.],[0.,1.],[0.,.9],1.)
            expected=pressure_bracket([1.,2.],[1.],[.9],1.)
            self.assertEqual(actual,expected)
            self.assertEqual(pressure_bracket([0.,1.],[0.],[0.],1.),(0.,0.))

    def test_massless_origin(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            np.testing.assert_equal(k(np.array([0.,1.]),0.),[0.,1.])
            np.testing.assert_equal(p3(np.array([0.,1.]),0.),[0.,1.])
            self.assertEqual(pressure_bracket([0.,1.],[1.],[.5],0.),(.5,.5))
            self.assertEqual(pressure_bracket([0.,1.],[1.],[0.],0.),(0.,0.))

    def test_invalid_inputs(self):
        cases=[([0.,1.],[-1.],[-.2],1.),
               ([0.,1.],[0.],[.2],1.),
               ([0.,1.],[1.],[-.2],1.),
               ([0.,1.],[1.],[.2],-1.),
               ([0.,1.],[1.],[.2],float("inf")),
               ([0.,1.],[float("nan")],[.2],1.),
               ([0.,1.],[1.],[float("nan")],1.),
               ([0.,float("inf")],[1.],[.2],1.),
               ([0.,1.],[1.,2.],[.2],1.),
               ([1.,0.],[1.],[.2],1.),
               ([-1.,1.],[1.],[.2],1.),
               ([0.,0.],[1.],[0.],1.),
               ([0.,1.],[1.],[1.],1.),
               ([0.,1.,2.],[0.,0.],[0.,.2],1.)]
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for edges,n,Q,m in cases:
                with self.subTest(edges=edges,n=n,Q=Q,m=m):
                    with self.assertRaises(ValueError):
                        pressure_bracket(np.array(edges),np.array(n),np.array(Q),m)

    def test_valid_positive_mass(self):
        edges=np.array([0.,1.,2.]); n=np.array([2.,3.]); Q=np.array([.4,2.7]); m=1.
        lo,hi=pressure_bracket(edges,n,Q,m)
        kl=k(edges[:-1],m); kh=k(edges[1:],m); K=Q/n
        f=(K-kl)/(kh-kl)
        expected=n@((1-f)*p3(kl,m)+f*p3(kh,m)),n@p3(K,m)
        self.assertEqual((lo,hi),expected)
        self.assertLessEqual(lo,hi)

if __name__=="__main__":
    unittest.main()
