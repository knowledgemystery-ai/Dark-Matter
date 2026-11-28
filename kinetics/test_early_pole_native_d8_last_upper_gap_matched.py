from fractions import Fraction as F
import unittest

from early_pole_native_d8_last_upper_gap_matched import contrast,direct_gross


class OneScalarBin(unittest.TestCase):
    def test_exact_normalized_gross_invariant_under_constant_factor(self):
        val=[(F(1),(F(1),F(4))),(F(2),(F(2),F(1)))]
        M,q=direct_gross(val)
        self.assertEqual(M,[F(3),F(5)])
        self.assertEqual(q,[F(5,3),F(6,5)])
        u,v=F(17,2),F(15,2)
        C,z=direct_gross([(a,(u*b,v*c)) for a,(b,c) in val])
        self.assertEqual(C,[F(3)*u,F(5)*v])
        self.assertEqual(z,q)
        with self.assertRaisesRegex(ArithmeticError,'positive gross'):
            direct_gross([(F(1),(F(0),F(1)))])

    def test_outward_earlier_mesh_bracket_differences(self):
        a,b=contrast([1.,2.],[3.,4.])
        self.assertLess(a,1.)
        self.assertGreater(b,3.)


if __name__=='__main__':
    unittest.main()
