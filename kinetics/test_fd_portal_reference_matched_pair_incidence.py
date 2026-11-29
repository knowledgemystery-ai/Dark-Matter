from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_balanced_pair_incidence import entropy,parts
from fd_portal_reference_matched_pair_incidence import matched,odds_bracket


class TestReferenceMatched(TestCase):
    def test_exact_directed_counts_and_entropy_tradeoff(self):
        T=.12
        p=np.array([.10,.18,.31,.45,.60])
        a=np.array([.13,.27,.28,.54])
        b=np.array([.17,.46,.38,.57])
        U=np.array([.2,.5,.1,.7])
        def f(E):
            return -E/.08
        F,R,W,ell,keep=matched(p,a,b,U,T,f)
        self.assertTrue(keep.all())
        self.assertTrue(np.all(F>=0.) and np.all(R>=0.))
        ref=np.stack((W,W*np.exp(ell)))
        y=parts(F,R,expit(f(p)))
        np.testing.assert_allclose(y.sum(axis=1),2*ref.sum(axis=1),rtol=4e-15)
        eq=parts(F,R,expit(-p/T))
        np.testing.assert_allclose(eq[0],eq[1],rtol=6e-15,atol=1e-17)
        original=(W*np.expm1(ell))@ell
        self.assertGreater(entropy(F,R,expit(f(p)),p,T)[1],original)

    def test_exact_constant_odds_coordinate_falls_back_to_energy(self):
        T=.1
        p=np.array([.11,.13,.2])
        Q=np.array([.12,.165])
        ok,_,w,ell=odds_bracket(Q,p,lambda E:-E/T,T)
        self.assertTrue(ok.all())
        np.testing.assert_array_equal(ell,0.)
        np.testing.assert_allclose(w,np.ones((2,2))*.5,rtol=3e-15)
