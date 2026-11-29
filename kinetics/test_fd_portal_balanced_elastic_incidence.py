from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_balanced_elastic_incidence import compress_elastic, elastic_rhs, elastic_jacobian, entropy


def verify():
    T=.07
    p=np.array([.10,.15,.22,.31,.45])
    E=np.array([[.117,.23,.311],[.14,.179,.354]])
    w=np.array([[[2.,1.2,.6],[1.2,1.3,1.4],[.6,1.4,.7]],
                [[1.8,.3,.4],[.3,.5,1.4],[.4,1.4,.9]]])
    exact=w*np.exp((E[:,:,None]-E[:,None,:])/(2*T))
    B=compress_elastic(E,exact,p,T,True)
    M=compress_elastic(E,exact,p,T,False)
    assert (B>=0).all() and (M>=0).all()
    for eta in (-1.,0.,1.):
        f=expit(eta-p/T)
        assert np.max(abs(elastic_rhs(B,f)))<1.3e-15
        assert np.max(abs(elastic_rhs(M,f)))>1e-4
    g=np.linspace(-.015,.02,len(p)); h=.4
    y=(elastic_rhs(B,f+h*g)-elastic_rhs(B,f-h*g))/(2*h)
    np.testing.assert_allclose(y,elastic_jacobian(B,f,g),rtol=2e-14,atol=2e-16)
    assert abs(elastic_rhs(B,np.array([.2,1.,.7,0.,.15])).sum())<1e-14



class TestBalancedElastic(TestCase):
    def test_equal_temperature_fd_and_jacobian(self):
        verify()

    def test_entropy_and_near_equilibrium_challenge(self):
        p=np.array([.13,.27,.50])
        E=np.array([[.15,.28,.41]])
        T=.09
        S=np.array([[[.7,1.2,.9],[1.2,.6,.3],[.9,.3,.4]]])
        W=S*np.exp((E[:,:,None]-E[:,None,:])/(2*T))
        naive=compress_elastic(E,W,p,T,False)
        balanced=compress_elastic(E,W,p,T,True)
        f0=expit(-p/T)
        d=elastic_rhs(naive,f0)
        f=expit(-p/T+1e-5*d/max(abs(d)))
        a,b,c,_=entropy(balanced,f,p,T)
        self.assertGreater(b,0.)
        self.assertGreaterEqual(c,0.)
        np.testing.assert_allclose(a,b,rtol=2e-6,atol=1e-14)
        self.assertLess(entropy(naive,f,p,T)[1],0.)
