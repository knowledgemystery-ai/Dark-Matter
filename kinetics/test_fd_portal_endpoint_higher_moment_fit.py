from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_endpoint_higher_moment_fit import constrained_fit, fit


class TestPhysicalMomentFit(TestCase):
    def test_exact_manufactured_family_and_invariance_to_force_units(self):
        x=np.linspace(.005,.4,80)
        v=.1+x*x
        m=.02
        E=np.hypot(x,m)
        basis=np.array([np.ones_like(x),E-m,x*x/E,x*x/E**2])
        exact=expit(np.array([-.7,-10.,-20.,.7])@basis)
        anchor,_=fit(v,basis[1],exact)
        g,memo=constrained_fit(v,exact,basis,anchor)
        np.testing.assert_allclose(g,exact,atol=2e-15,rtol=3e-13)
        self.assertLess(memo["relative_entropy_per_particle"],1e-22)
        h,_=constrained_fit(v,exact,basis*np.array([1.,1e3,1e3,1.])[:,None],anchor)
        np.testing.assert_allclose(g,h,atol=2e-15,rtol=3e-13)

    def test_more_constraints_cannot_increase_entropy_gap(self):
        x=np.geomspace(.001,.65,104)
        V=x*x
        m=.02
        E=np.hypot(x,m)
        A=np.array([np.ones_like(x),E-m,x*x/E,x*x/E**2])
        f=expit(-.5-18*A[1]-4.*A[3]+.06*np.cos(18*x))
        g,_=fit(V,A[1],f)
        values=[constrained_fit(V,f,A[:j],g)[1]["entropy_gap"] for j in (2,3,4)]
        self.assertTrue(np.all(np.diff(values)<0.))
