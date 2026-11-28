from fractions import Fraction as F
import unittest

from early_pole_native_d8_full_normalized_order import conditional,normalized


class OrderedHeldWeights(unittest.TestCase):
    def test_separate_measures_give_stricter_finite_bounds(self):
        def p(s):
            return [[[(1+s),F(1),s] for _ in range(3)] for _ in range(2)]
        A=normalized([p(F(3,2)),p(F(3,2))])
        B=normalized([p(F(2)),p(F(2))])
        y=conditional(A,B,0)
        self.assertEqual(F(y['constant_ratio_exact']),F(3,4))
        self.assertEqual(F(y['within_band_multiplicative_sufficient_exact']),F(8,7))
        self.assertGreater(y['lower_margin_at_1p10_if_newer_net_nonpositive'],0)
        with self.assertRaisesRegex(ArithmeticError,'weighted ordering'):
            conditional(B,A,0)


if __name__=='__main__':
    unittest.main()
