"""Finite-momentum regression controls for the held on-shell decay clock."""
import unittest
import mpmath as mp
import numpy as np
from early_pole_decay_mode_clock_reference import G, control, intervals, kernel, parent_integral


def reference(M, m, b, p, mu=None):
    # Independent direct Lorentz endpoint arithmetic at high precision.
    with mp.workdps(100):
        M, m, b, p = map(mp.mpf, (M,m,b,p))
        E = mp.sqrt(m*m+p*p)
        A = (M*M+m*m-b*b)/2
        D = mp.sqrt(A*A-M*M*m*m)
        lo = (A*E-p*D)/(m*m) if m else (A*A+M*M*p*p)/(2*A*p)
        width = 2*p*D/(m*m) if m else mp.inf
        fac = mp.mpf(G)*M*M*M/(2*E*p*D)
        fd = lambda y: 1/(1+mp.exp(y))
        if mu is None:
            val = mp.log1p(mp.exp(-lo))-mp.log1p(mp.exp(-lo-width))
            stim = val
        else:
            mu = mp.mpf(mu)
            width = min(width,max(90-lo,30))
            val = width*mp.quad(lambda t:fd(lo+width*t)*fd(E+mu-lo-width*t),[0,1])
            stim = val*(-mp.expm1(E+mu))
        return float(fac*val),float(fac*stim)


class ClockWidthTests(unittest.TestCase):
    def check_case(self,M,m,b,p,mu=None,tol=2e-10):
        z=kernel(M,m,b,p,mu)
        want=reference(M,m,b,p,mu)
        for key, v in zip(('seed_over_width','stimulus_over_width'),want):
            self.assertTrue(np.isfinite(z[key]),key)
            if v == 0:
                self.assertEqual(z[key],0)
            else:
                self.assertLessEqual(abs(z[key]/v-1),tol,(p,b,mu,key,z[key],v))

    def test_sub_ulp_seed_massless_partner(self):
        self.check_case(.005,5.6e-5,0.,1e-24)

    def test_sub_ulp_seed_massive_partner(self):
        self.check_case(.005,5.6e-5,.003,1e-24)

    def test_rounded_nonzero_width_seed(self):
        self.check_case(.005,5.6e-5,0.,1e-20)

    def test_sub_ulp_thermal_absorption(self):
        self.check_case(.005,5.6e-5,.003,1e-24,-.55*5.6e-5)

    def test_sub_ulp_thermal_emission(self):
        self.check_case(.005,5.6e-5,0.,1e-24,-2*5.6e-5)

    def test_rounded_nonzero_width_thermal(self):
        self.check_case(.005,5.6e-5,.003,1e-20,-.55*5.6e-5)

    def test_width_ladder(self):
        for p in (1e-10,1e-16,1e-22,1e-30,1e-40):
            with self.subTest(p=p): self.check_case(.005,5.6e-5,0.,p)

    def test_moderate_width(self):
        for p in (1e-6,4.1e-6,.01):
            with self.subTest(p=p):
                self.check_case(.005,.0019,.003,p)
                self.check_case(.005,.0019,.003,p,-.002)

    def test_massless_scalar_unbounded_width(self):
        self.check_case(.005,0.,0.,4.1e-6)
        self.check_case(.005,0.,0.,4.1e-6,-2e-6)

    def test_closed_channel(self):
        self.assertIsNone(kernel(.005,.003,.003,1e-24))

    def test_thermal_balance(self):
        E=intervals(.005,5.6e-5,.003,1e-24)[0]
        z=kernel(.005,5.6e-5,.003,1e-24,-E)
        self.assertGreater(z['seed_over_width'],0)
        self.assertEqual(z['stimulus_over_width'],0.)

    def test_legacy_endpoints(self):
        self.assertAlmostEqual(parent_integral(0.,1.),float(mp.log(2)-mp.log1p(mp.exp(-1))),places=14)
        self.assertEqual(parent_integral(.2,.2),0.)

    def test_original_integral_controls(self):
        z=control(.005)
        self.assertLess(z['total_seed_time_dilated_count_max_defect'],1e-7)
        self.assertLess(z['independent_FD_gain_loss_max_defect'],3e-7)
        self.assertLess(z['finite_mass_zero_momentum_max_defect'],5e-10)


if __name__=='__main__': unittest.main()
