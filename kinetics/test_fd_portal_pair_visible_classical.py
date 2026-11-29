from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_pair_projection_probe import event_arrays, leptons, rule
from positive_fd_portal_quadrature_reference import PositivePortal


class TestVisibleClassicalPair(TestCase):
    def test_boltzmann_leg_preserves_reciprocity_and_removes_only_visible_blocking(self):
        T,D=.0477,.031
        p=PositivePortal((8,11,14), 75.)
        a,b,F,R,rc=event_arrays(p,T,D,True,False,True)
        x,y,U,V,fd=event_arrays(p,T,D,True,False)
        np.testing.assert_array_equal(a,x)
        np.testing.assert_array_equal(b,y)
        np.testing.assert_allclose(F,R*np.exp(-(a+b)/T),rtol=2e-13,atol=1e-280)
        np.testing.assert_allclose(U,V*np.exp(-(a+b)/T),rtol=2e-13,atol=1e-280)
        np.testing.assert_allclose(rc.sum(axis=0),np.stack((F,R)),rtol=2e-14,atol=1e-290)
        self.assertGreater(np.max(R-V),0.)
        self.assertTrue(np.all(R >= V*(1.-2e-14)))
        self.assertTrue(np.all(R <= 4.*V*(1.+2e-14)))

        M,Q,k,_,_=p.geometry(max(T,D))
        z,w=rule(14)
        z,w=(z+1.)/2,w/2
        for i,m in enumerate(leptons):
            use=M>2*m
            split=k[use,:,None]*np.sqrt(1.-4*m*m/M[use]**2)[:,None,None]*z/2
            e=Q[use,:,None]/2
            expected=(expit((e-split)/T)*expit((e+split)/T))@w
            get=lambda t: t[i,1].reshape(M.size,11,14)[use].sum(axis=-1)
            np.testing.assert_allclose(get(fd)/get(rc),expected,rtol=1e-13,atol=0.)

    def test_does_not_allow_spin_quadrupole_in_classical_leg(self):
        with self.assertRaises(ValueError):
            event_arrays(PositivePortal(),.04,.03,visible_classical=True)
