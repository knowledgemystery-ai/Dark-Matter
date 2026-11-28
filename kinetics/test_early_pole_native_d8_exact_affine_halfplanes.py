from fractions import Fraction as F
import unittest

from early_pole_native_d8_exact_affine_halfplanes import close


class TestExactConvexClosure(unittest.TestCase):
    def test_square_exact_rational_corners(self):
        a=close([('u>0',F(1),F(0),F(0)),('u<2',F(-1),F(0),F(2)),
                 ('s>-1',F(0),F(1),F(1)),('s<1',F(0),F(-1),F(1))])
        self.assertEqual(a['closure_anchor_scale_projection'],[0.,2.])
        self.assertEqual(a['closure_slope_projection'],[-1.,1.])
        self.assertEqual({(x['u'],x['s']) for x in a['closure_vertices']},
                         {('0','-1'),('0','1'),('2','-1'),('2','1')})

    def test_positive_normal_slice_does_not_fake_a_bounded_region(self):
        with self.assertRaisesRegex(ArithmeticError,'Unbounded'):
            close([('u positive',F(1),F(0),F(0))])
        with self.assertRaisesRegex(ArithmeticError,'not a common strict'):
            close([('u strictly above one',F(1),F(0),F(-1))])


if __name__=='__main__':
    unittest.main()
