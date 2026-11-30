"""Manufactured local controls; no physical production or historical-impact claim."""
import unittest
import numpy as np
import mpmath as mp
from early_pole_paired_hartree_matrix_reference import DirectDriver
from early_pole_paired_energy_ledger_reference import ledger
from early_pole_decay_mode_clock_reference import G, KAPPA


def toy(p, m, b=0.):
    d = DirectDriver(1, 1, 7.65175e-8, b, 1e-9)
    d.p = np.array([p])
    d.w = d.wf = np.array([1.])
    d.fed = np.array([0., 1.])
    d.ef = np.hypot(d.fed, b)
    d.n = 1
    d.gap = lambda x, u: m
    return d


def oracle(x, m, b, p, u=0., f=0.):
    with mp.workdps(90):
        x, m, b, p, u, f = map(mp.mpf, (x, m, b, p, u, f))
        E = mp.sqrt(p*p+m*m)
        D = mp.sqrt((x*x-(m+b)**2)*(x*x-(m-b)**2))/2
        A0 = (x*x+m*m-b*b)/2
        lo = (x*x*E*E+D*D)/(A0*E+p*D)
        span = 2*p*D/(m*m)
        assert E+b < lo < lo+span < E+mp.sqrt(1+b*b)
        fac = mp.mpf(KAPPA)*mp.mpf(G)*x*((x+b)**2-m*m)/(E*p)
        fd = lambda v: 1/(1+mp.exp(v))
        a = span*mp.quad(lambda s: fd(lo+s*span), [0, 1])
        j = span*mp.quad(lambda s: (lo+s*span)*fd(lo+s*span), [0, 1])
        net = a*(1-f)+u*(a-span*f)
        true = j*(1-f)+u*(j-span*(lo+span/2)*f)
        return tuple(map(float, (fac*a, fac*span, fac*net*(E+mp.mpf('.5')), fac*true)))


class PairedOverlap(unittest.TestCase):
    def test_narrow_massless_fermion_rate_and_ledger(self):
        x, m = .005, 5.6e-5
        for p in (1e-28, 1e-24, 1e-22, 1e-21, 1e-20, 1e-19, 1e-18, 1e-15, 1e-12):
            with self.subTest(p=p):
                d = toy(p, m)
                a, dd = d.kernels(x, m)
                ref = oracle(x, m, 0., p, .3, .2)
                v = ledger(d, x, np.array([.3]), np.array([.2]))
                np.testing.assert_allclose([a[0,0], dd[0,0], v[1], v[0]], ref, rtol=3e-13, atol=0.)

    def test_narrow_finite_fermion_driver(self):
        x, m, b = .005, 5.6e-5, .003
        for p in (1e-28, 1e-24, 1e-20, 1e-15, 1e-12):
            with self.subTest(p=p):
                d = toy(p, m, b)
                a, dd = d.kernels(x, m)
                np.testing.assert_allclose([a[0,0],dd[0,0]],oracle(x,m,b,p)[:2],rtol=3e-13,atol=0.)

    def test_shared_projected_energy_on_normal_grids(self):
        for ns, nf in ((65,90),(130,190)):
            d = DirectDriver(ns,nf,7.65175e-8,0.,1e-9)
            u=.3*np.exp(-d.p)
            b=.2*np.exp(-(d.fed[1:]+d.fed[:-1])/2)
            for x in (.005,.01,.05):
                for m in (x*1e-9,x*.001,x*.25,x*.9):
                    with self.subTest(ns=ns,nf=nf,x=x,m=m):
                        d.gap=lambda x,u,m=m:m
                        a,dd=d.kernels(x,m)
                        R=a*(1-b)+u[:,None]*(a-dd*b)
                        expected=d.w@(R*(np.hypot(d.p,m)[:,None]+(d.fed[1:]+d.fed[:-1])/2)).sum(axis=1)
                        actual=ledger(d,x,u,b)[1]
                        self.assertLessEqual(abs(actual-expected),3e-14*max(abs(expected),1e-100))

    def test_shared_projected_energy_narrow_round_up(self):
        d=toy(1e-20,5.6e-5)
        x,m=.005,5.6e-5
        a,_=d.kernels(x,m)
        v=ledger(d,x,np.array([0.]),np.array([0.]))
        self.assertAlmostEqual(v[1],a[0,0]*(np.hypot(d.p[0],m)+.5),places=14)

    def test_empty_closed_channel_and_disjoint_support(self):
        d=toy(1e-24,5.6e-5)
        a,dd=d.kernels(.005,.005)
        self.assertEqual(a[0,0],0.); self.assertEqual(dd[0,0],0.)
        d.fed=d.ef=np.array([.5,1.]); a,dd=d.kernels(.005,5.6e-5)
        self.assertEqual(a[0,0],0.); self.assertEqual(dd[0,0],0.)


if __name__ == '__main__':
    unittest.main()
