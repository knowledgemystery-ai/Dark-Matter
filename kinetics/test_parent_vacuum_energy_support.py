"""Targeted numerical support regression for the finite-mass vacuum reference.
Run: OPENBLAS_NUM_THREADS=1 python kinetics/test_parent_vacuum_energy_support.py
"""
import unittest
import numpy as np
from scipy.special import expit, roots_legendre
from massive_fv_fixed_bath_reference import parent_vacuum_gain


def rectangle_reference(e,r,M,m,b):
    # Algebraic on-shell inequality with a conservative whole-rectangle bound.
    K=(M*M-m*m-b*b)/2
    D=np.sqrt((M-m-b)*(M+m+b)*(M-m+b)*(M+m-b))/2
    margin=m*m*r[-1]**2+b*b*e[-1]**2-2*K*e[0]*r[0]+K*K-m*m*b*b
    assert margin<0
    # Change variables from p_parent and angle to the two daughter energies.
    x,w=roots_legendre(24)
    ee=e[0]+(e[-1]-e[0])*(x+1)/2
    rr=r[0]+(r[-1]-r[0])*(x+1)/2
    W=w[:,None]*w[None,:]*expit(-ee[:,None]-rr[None,:])
    pref=4/(2*np.pi**2)*M**3/(2*D)*(e[-1]-e[0])*(r[-1]-r[0])/4
    return pref*np.array([W.sum(),(W*ee[:,None]).sum(),(W*rr[None,:]).sum()])


def moments(e,r,M,m,b):
    return np.array([parent_vacuum_gain(e,r,M,m,b,mo)
                     for mo in (None,"boson","fermion")])


class ParentSupportTest(unittest.TestCase):
    def test_thin_rectangles(self):
        M,m,b=.1,.008,.018
        for a,c in ((1.,2.),(.3,.7),(2.,3.)):
            for width in (1e-3,1e-4,1e-5,1e-6):
                with self.subTest(a=a,c=c,width=width):
                    e=np.array([a,a+width]); r=np.array([c,c+1.3*width])
                    ref=rectangle_reference(e,r,M,m,b)
                    got=moments(e,r,M,m,b)
                    self.assertTrue(np.all(ref>0))
                    np.testing.assert_allclose(got,ref,rtol=1e-8,atol=0)

    def test_archived_domains(self):
        for M,rm,rb,ref in (
            (.1,.08,.18,[.016495908458585243,.017760006429468844,.018708179250136854]),
            (.005,.08,.18,[.0008332930206058435,.0008896996395431787,.0009371990039101744]),
            (.1,8.6e-7,.2,[.016495908458592515,.017504729131467476,.018963456547072554]),
        ):
            with self.subTest(M=M,rm=rm,rb=rb):
                m,b=M*rm,M*rb
                e=np.hypot([2e-5,24.],m); r=np.hypot([2e-5,24.],b)
                np.testing.assert_allclose(moments(e,r,M,m,b),ref,rtol=1e-9,atol=0)

    def test_no_parent_energy_support(self):
        self.assertEqual(parent_vacuum_gain(np.array([.008,.009]),
                         np.array([.018,.019]),.1,.008,.018),0.)

    def test_nonfinite_parent_support(self):
        with self.assertRaisesRegex(ValueError,"nonfinite parent energy support"):
            parent_vacuum_gain(np.array([.01,np.inf]),np.array([.02,.03]),
                               .1,.008,.018)


if __name__=="__main__":
    unittest.main()
