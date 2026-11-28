from fractions import Fraction
import unittest

from early_pole_native_d8_middle_signed_comparison import Q,derive,net_box


class TestHeldGrossOrder(unittest.TestCase):
    def test_raw_net_sign_can_be_neutral(self):
        (_, _),s=net_box((10,10),(1,3),Fraction(1,5))
        self.assertEqual(s,0)

    def test_selective_inverse_survival_can_reverse_sign(self):
        d4=dict(q=Q,diagnostic_occupation=.2,rows=[{'moments':[[10.,1.,9.]]*3}]*2)
        d8=dict(n=.2,q=Q,
                weighted_moments_both_D8_meshes=[[[2.,.5,1.5]]*3]*2,
                weighted_D8_over_D4_low_high=[[[.2,.5,1./6]]*3]*2,
                held_net_middle_D8=[-.21,-.19],observed_D8_sign=-1)
        z=derive(d4,d8)
        self.assertEqual([k['sign_D4'] for k in z],[1]*3)
        self.assertEqual([k['sign_D8'] for k in z],[-1]*3)
        self.assertTrue(z[0]['observed_inverse_over_forward_change_D8_relative_to_D4'][0]>2.)
        self.assertTrue(z[0]['critical_inverse_over_forward_change_D8_relative_to_D4'][1]<2.)

    def test_aperture_match_before_sign_math(self):
        with self.assertRaisesRegex(ArithmeticError,'Matched exact'):
            derive({'q':[0.,1.]},{'n':.1,'q':Q})


if __name__=='__main__':
    unittest.main()
