"""Synthetic incidence, Pauli-stage and Jacobian controls."""
from unittest import TestCase

import numpy as np

from fd_portal_pair_incidence import compress, rates, response
from fd_portal_pair_projection_core import deposit
from fd_portal_fixed_chart_pair_feedback import (
    LAM, at_time, ssp_segment, value,
)


def verify():
    rng=np.random.default_rng(127)
    n=93
    e=np.linspace(.043,.221,n)
    draws=rng.uniform(.032,.230,size=(2,3000))
    f=rng.random(n)
    f[0]=0.
    f[1]=1.
    raw=rng.random((2,3000))
    v=np.linspace(.01,.15,n)**2
    m=compress(e,*draws,*raw)
    assert np.all(m>=0.) and np.array_equal(m,m.swapaxes(1,2))
    g,l,K,E,A,B=rates(m,f,e,v)
    ref=deposit(f,e,*draws,*raw)
    for a,b in zip((g,l,K,E),(ref[0],ref[1],ref[2],ref[4]),strict=True):
        np.testing.assert_allclose(a,b,rtol=3e-15)
    assert l[0]==0. and g[1]==0.
    delta=(.35+.3*rng.random(n)-f)*.01
    s0,j,q = response(m,f,delta,v)
    shifted=rates(m,f+delta,e,v)
    np.testing.assert_allclose(s0,(g-l)/v,rtol=8e-15,atol=5e-13)
    np.testing.assert_allclose(s0+j+q,(shifted[0]-shifted[1])/v,rtol=8e-15,atol=6e-13)
    h=.97/max(A+B)
    f1=(1-h*(A+B))*f+h*A
    assert np.all((f1>=0)&(f1<=1))
    np.testing.assert_allclose(v@(f1-f),h*(sum(g)-sum(l)),rtol=8e-14)


class TestPairFeedback(TestCase):
    def test_positive_incidence_and_quadratic_reclosure(self):
        verify()

    def test_vectorized_and_independent_response(self):
        pivot=np.array([.1,.2,.35,.7])
        ea=np.array([.11,.19,.29,.41,.63])
        eb=np.array([.14,.23,.28,.3,.65])
        f=np.array([.6,.25,.12,.005])
        v=np.array([1.,2.,4.,8.])
        w=np.array([.3,.2,.1,.7,1.])
        M=compress(pivot,ea,eb,w,.2*w)[:2]
        ds=np.reshape(np.linspace(-.01,.01,12),(3,4))
        a,b,c=value(M,f,v,ds)
        for d,lin,q in zip(ds,b,c,strict=True):
            r=response(M,f,d,v)
            np.testing.assert_allclose(a,r[0],rtol=3e-15)
            np.testing.assert_allclose(lin,r[1],rtol=3e-15)
            np.testing.assert_allclose(q,r[2],rtol=3e-15)

    def test_ssp_forward_gate_and_nonnegative_time_interpolation(self):
        A=np.array([[[.2,.1],[.1,.3]],[[.05,0.],[0.,.07]]])
        B=A/3
        self.assertTrue(np.all(at_time(A,B,.37)>=0))
        f=np.array([1.,0.])
        z=np.zeros((len(LAM),len(f)))
        val,r=ssp_segment(A,B,f,np.ones_like(f),z,.1,4)
        self.assertLess(r,1.)
        self.assertTrue(np.all((f+val>=0)&(f+val<=1)))
        with self.assertRaises(ArithmeticError):
            ssp_segment(A,B,f,np.ones_like(f),z,20.,1)
