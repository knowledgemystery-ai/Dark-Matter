"""Targeted finite-domain regressions (not a physical parameter scan)."""
from decimal import Decimal, localcontext
import unittest
import warnings

import numpy as np

from massive_shell_moments import shell_weights


def exact_massless(a, b):
    with localcontext() as ctx:
        ctx.prec = 100
        a, b = Decimal.from_float(a), Decimal.from_float(b)
        return float((b**3-a**3)/3), float((b**4-a**4)/4)


class ShellDomainTests(unittest.TestCase):
    def check_massless(self, a, b):
        n, e = exact_massless(a, b)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            got = np.array(shell_weights([a, b], 0.0))[:, 0]
        np.testing.assert_allclose(got, [n, e, e, 0.0], rtol=3e-15, atol=0)

    def test_massless_large_rest_boundary(self):
        self.check_massless(0.0, 1.5e77)

    def test_massless_large_nonzero_lower_edge(self):
        self.check_massless(1.0e77, 1.5e77)

    def test_massless_large_narrow_shell(self):
        self.check_massless(1.5e77, np.nextafter(1.5e77, np.inf))

    def test_massless_ordinary(self):
        self.check_massless(0.01, 1.0)

    def test_massive_large_mass_finite_energy(self):
        # At q/m <= 1e-308, the omitted relative q^2/m^2 term is <1e-615.
        m = 1e308
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            n, e, p, t = np.array(shell_weights([0.0, 1.0], m))[:, 0]
        np.testing.assert_allclose([n, e, t], [1/3, m/3, m/3], rtol=3e-15, atol=0)
        # p3 ~ 1/(5m) is subnormal, so allow a few ulps rather than relative accuracy.
        self.assertLessEqual(abs(p-2e-309), 32*np.nextafter(0.0, 1.0))

    def test_overflowing_shell_mean(self):
        # Both returned weights can be normal while their ratio overflows.
        with self.assertRaises(ValueError):
            shell_weights([0.0, 1.0], np.finfo(float).max)

    def test_subnormal_number_must_not_return_zero_energy(self):
        # Actual N ~ 9e-324; actual E ~ 9e-224. A binary64 quadrature
        # using subnormal node number weights cannot certify this shell.
        with self.assertRaises(ValueError):
            shell_weights([0.0, 3e-108], 1e100)

    def test_unrepresentable_number_must_not_return_zero_energy(self):
        with self.assertRaises(ValueError):
            shell_weights([0.0, 1e-108], 1e308)

    def test_unrepresentable_energy(self):
        with self.assertRaises(ValueError):
            shell_weights([0.0, 1e78], 0.0)

    def test_massive_unrepresentable_energy(self):
        with self.assertRaises(ValueError):
            shell_weights([0.0, 10.0], 1e308)

    def test_subnormal_energy(self):
        with self.assertRaises(ValueError):
            shell_weights([0.0, 1e-80], 0.0)

    def test_unrepresentable_number_large(self):
        with self.assertRaises(ValueError):
            shell_weights([0.0, 1e110], 0.0)

    def test_mixed_shells_fail_as_unit(self):
        with self.assertRaises(ValueError):
            shell_weights([0.0, 3e-108, 1e-100], 1e100)

    def test_regular_massive_identity(self):
        n, e, p, t = shell_weights([0.0, .01, 1.0, 10.0], 0.1)
        self.assertTrue(np.all(n > 0))
        np.testing.assert_allclose(e, p+t, rtol=2e-15, atol=0)


if __name__ == "__main__":
    unittest.main()
