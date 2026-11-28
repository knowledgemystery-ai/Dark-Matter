from fractions import Fraction
import unittest

from finite_mass_qed_native_transfer_azimuth_signed_budget import signed_budget


class TestSignedBudget(unittest.TestCase):
    def test_strict_cancellation(self):
        b=signed_budget([1,1],[1,-1],Fraction(1,100))
        self.assertEqual(b['sign_from_bound'],0)
        self.assertIsNone(b['upper_relative_error_to_exact_signed_value'])

    def test_global_positive_or_negative(self):
        a=signed_budget([2,1],[1,-1],Fraction(1,100))
        b=signed_budget([2,1],[-1,1],Fraction(1,100))
        self.assertEqual(a['sign_from_bound'],1)
        self.assertEqual(b['sign_from_bound'],-1)
        self.assertEqual(a['azimuth_only_interval'],[-b['azimuth_only_interval'][1],-b['azimuth_only_interval'][0]])
        self.assertGreater(a['upper_relative_error_to_exact_signed_value'],.03)


if __name__=='__main__':
    unittest.main()
