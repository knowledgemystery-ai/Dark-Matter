"""Targeted pressure readout tests for the isolated scalar oscillator."""
import math
import unittest

from scipy.integrate import quad

from early_pole_coherent_pressure_character_reference import average


def turning_point_reference(A, m, lam):
    """Time average via phi=A*sin(theta), not Jacobi elliptic functions."""
    v2 = .5*m*m*A*A
    v4 = lam*A**4/24
    rho = v2+v4
    a, b = v2/rho, v4/rho

    def weight(theta):
        return 1/math.sqrt(a+b*(1+math.sin(theta)**2))

    def integrate(f):
        return quad(f, 0, math.pi/2, epsabs=2e-13, epsrel=2e-13)[0]

    return b*integrate(lambda t: math.sin(t)**4*weight(t))/integrate(weight)


class PressureTests(unittest.TestCase):
    def test_harmonic_limit(self):
        for order in (24, 96, 192):
            with self.subTest(order=order):
                self.assertEqual(average(1., 1., 0., order)['w'], 0.)

    def test_quartic_limit(self):
        for order in (24, 96, 192):
            with self.subTest(order=order):
                self.assertAlmostEqual(average(1., 0., 1., order)['w'], 1/3, places=12)

    def test_mixed_pressure_relative_accuracy(self):
        for ratio in (1e-12, 1e-10, 1e-8, 1e-6, 1e-4, .03, .1, .3, 1., 3., 10., 30., 1e7):
            for order in (24, 96, 192):
                with self.subTest(ratio=ratio, order=order):
                    A=math.sqrt(12)*ratio
                    observed=average(A, 1., 1., order)
                    reference=turning_point_reference(A, 1., 1.)
                    self.assertGreater(observed['w'], 0.)
                    self.assertLess(abs(observed['w']/reference-1), 2e-11)
                    self.assertLess(observed['numerical_residual'], 3e-12)

    def test_reported_pressure_shape(self):
        for m in (5e-11, 1e-10):
            lam=7.65175e-8
            seq=math.sqrt(12/lam)*m
            for ratio in (.03, .1, .3, 1., 3., 10., 30., 1.1e7, 1.25e7):
                with self.subTest(m=m, ratio=ratio):
                    A=seq*ratio
                    self.assertLess(abs(average(A,m,lam,96)['w']/turning_point_reference(A,m,lam)-1), 2e-11)


if __name__ == '__main__':
    unittest.main()
