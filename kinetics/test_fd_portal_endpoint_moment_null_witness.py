from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_endpoint_moment_null_witness import BANDS, bump, perturbation


class TestFourMomentCounterexample(TestCase):
    def test_manufactured_reversible_ambiguity(self):
        q=np.linspace(0,64,2049)
        p=.005*q
        v=1e-7+(p+.001)**2
        E=np.hypot(.02,p)
        A=np.array([np.ones_like(E),E-.02,p*p/E,p*p/E**2])
        f=expit(-.3-q)
        d,r=perturbation(q,v,f,A)
        self.assertLess(r["maximum_scaled_null_residual"],1e-13)
        self.assertLess(r["maximum_total_relative_residual"],2e-15)
        self.assertTrue(np.all(np.diff(f+d)<0.))
        self.assertTrue(np.all(np.diff(f-d)<0.))
        self.assertGreater(np.dot((q>16)*q*v,d),0.)

    def test_smooth_compact_windows(self):
        for a,b in BANDS:
            np.testing.assert_array_equal(bump(np.array([a-.01,a,(a+b)/2,b,b+.01]),a,b),[0,0,1,0,0])
