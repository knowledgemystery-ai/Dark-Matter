from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_balanced_elastic_incidence import elastic_rhs
from fd_portal_elastic_mobility_time import MODES,interpolate,reconstruct


class TestInterpolation(TestCase):
    def test_midpoint_balance_with_changing_support(self):
        Ea=np.array([.11,.22,.4])
        Eb=np.array([.10,.19,.31])
        A=np.array([[.5,.1,0.],[.1,.8,.3],[0.,.3,0.]])
        B=np.array([[.4,0.,.2],[0.,.65,.5],[.2,.5,0.]])
        L,R=reconstruct(A,Ea,.08),reconstruct(B,Eb,.05)
        E=.4*Ea+.6*Eb
        T=.061
        for m in MODES[1:]:
            G=interpolate(L,R,.6,E,T,m)
            self.assertTrue(np.all(G>=0))
            self.assertEqual(G[2,2],0)
            np.testing.assert_allclose(elastic_rhs(G,expit(.2-E/T)),0.,atol=2e-16)
            np.testing.assert_allclose(interpolate(L,R,0.,Ea,.08,m),L,rtol=2e-15)
            np.testing.assert_allclose(interpolate(L,R,1.,Eb,.05,m),R,rtol=2e-15)
        self.assertGreater(np.max(abs(elastic_rhs(interpolate(L,R,.6,E,T,MODES[0]),expit(.2-E/T)))),1e-4)

    def test_empty_anchor_does_not_floor_support(self):
        E=np.array([.1,.2])
        Z=np.zeros((2,2))
        Q=np.array([[.2,.5],[.5,0.]])
        L=reconstruct(Q,E,.05)
        G=interpolate(L,Z,.2,E,.05,'mobility-log-amplitude')
        np.testing.assert_allclose(G,.8*L)
        self.assertEqual(G[1,1],0.)
        with self.assertRaises(ValueError):
            interpolate(L,Z,-.2,E,.05,'mobility-linear')
