"""Manufactured adverse controls; these do not run the physical event solver."""
from copy import deepcopy
import math
from types import SimpleNamespace
import unittest

import numpy as np

from one_to_two_both_massive_receipt_guard import validate_retained_clocks


class DualMassReceiptGuard(unittest.TestCase):
    def setUp(self):
        self.k = SimpleNamespace(nq=3, edges=np.array([.001, .002, .004, .01]))
        self.y = np.array([1., 2., 3., .2, .3, .4])
        # Independent explicit integration: the second shell is only partly cold.
        self.cold = ((.002**3-.001**3) + 2*(.003**3-.002**3))/(6*math.pi**2)
        self.total = ((.002**3-.001**3) + 2*(.004**3-.002**3) +
                      3*(.01**3-.004**3))/(6*math.pi**2)
        self.clocks = [dict(tGamma=t, N=self.total, cold_N_q003=self.cold,
                            total_N_rate=.4, direct_cold_rate_q003=-.1,
                            ledger_relative_over_gross=1e-9, limiter_fraction=.25)
                       for t in (.01, .02)]

    def test_crossing_cell_and_signed_rate(self):
        validate_retained_clocks(self.k, self.y, self.clocks)

    def test_changed_cold_count(self):
        self.clocks[-1]['cold_N_q003'] *= 1.05
        with self.assertRaisesRegex(ArithmeticError, 'cold count'):
            validate_retained_clocks(self.k, self.y, self.clocks)

    def test_tiny_cold_count_relative_check(self):
        self.y[:3] *= 1e-9
        for row in self.clocks:
            row['N'] *= 1e-9
            row['cold_N_q003'] *= 1e-9
        validate_retained_clocks(self.k, self.y, self.clocks)
        self.clocks[-1]['cold_N_q003'] *= 1.01
        with self.assertRaisesRegex(ArithmeticError, 'cold count'):
            validate_retained_clocks(self.k, self.y, self.clocks)

    def test_nonfinite_and_boolean_fields(self):
        for i in (0, 1):
            for field in self.clocks[i]:
                for bad in (float('nan'), float('inf'), float('-inf'), True, '0.01', None):
                    with self.subTest(i=i, field=field, bad=bad):
                        clocks = deepcopy(self.clocks)
                        clocks[i][field] = bad
                        with self.assertRaises(ArithmeticError):
                            validate_retained_clocks(self.k, self.y, clocks)

    def test_invalid_domain(self):
        for key, bad in [('tGamma', .015), ('N', 0.), ('cold_N_q003', -1.),
                         ('cold_N_q003', 2*self.total), ('ledger_relative_over_gross', -1.),
                         ('ledger_relative_over_gross', 2.1e-8), ('limiter_fraction', -1.),
                         ('limiter_fraction', 1.01)]:
            with self.subTest(key=key, bad=bad):
                clocks = deepcopy(self.clocks)
                clocks[0][key] = bad
                with self.assertRaises(ArithmeticError):
                    validate_retained_clocks(self.k, self.y, clocks)

    def test_invalid_states_and_clock_count(self):
        for bad in (self.y.reshape(6, 1), self.y[:-1],
                    np.r_[np.nan, self.y[1:]], np.r_[-1., self.y[1:]],
                    np.r_[self.y[:-1], 1.01]):
            with self.subTest(shape=bad.shape):
                with self.assertRaises(ArithmeticError):
                    validate_retained_clocks(self.k, bad, self.clocks)
        for clocks in ([], self.clocks[:1], self.clocks+[self.clocks[-1]]):
            with self.assertRaises(ArithmeticError):
                validate_retained_clocks(self.k, self.y, clocks)


if __name__ == '__main__':
    unittest.main()
