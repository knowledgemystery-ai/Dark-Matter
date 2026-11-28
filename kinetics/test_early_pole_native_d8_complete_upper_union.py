from fractions import Fraction as F
import unittest

from early_pole_native_d8_complete_upper_union import check_spans, EXPECTED, sum_ranges


class CompleteUnion(unittest.TestCase):
    def test_conservative_rational_sum(self):
        r=sum_ranges(['-1/4','-1/8'],['1/16','1/12'],['3/8','1/2'])
        self.assertEqual(r['exact_accumulated_inputs'],['3/16','11/24'])
        self.assertEqual(r['strict_sign'],1)
        self.assertLess(F(r['observed_held_box'][0]),F(3,16))
        self.assertGreater(F(r['observed_held_box'][1]),F(11,24))
        with self.assertRaisesRegex(ArithmeticError,'ordered'):
            sum_ranges([1,-1])

    def test_refuses_unmeasured_gap_and_duplicate_chart(self):
        A=dict(contiguous_union=EXPECTED[:2])
        B=dict(aperture=EXPECTED[1:3])
        C=dict(q=EXPECTED[1:3])
        U=dict(paths=[dict(level=k,q=EXPECTED[2:]) for k in (2,4,8)])
        self.assertEqual(sorted(check_spans(A,B,C,U)),[2,4,8])
        with self.assertRaisesRegex(ArithmeticError,'without'):
            check_spans(A,B,dict(q=[1.01e-5,EXPECTED[2]]),U)
        with self.assertRaisesRegex(ArithmeticError,'without'):
            check_spans(A,B,C,dict(paths=U['paths']+[U['paths'][0]]))


if __name__=='__main__':
    unittest.main()
