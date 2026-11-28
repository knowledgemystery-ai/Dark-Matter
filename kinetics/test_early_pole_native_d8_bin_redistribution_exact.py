from fractions import Fraction as F
from random import Random
import unittest
from early_pole_native_d8_bin_redistribution_exact import independent_vertex_loss, loss_envelope


class ExactBalancedBox(unittest.TestCase):
    def test_unequal_weights_and_partial_pivot(self):
        a=list(map(F,[1,0,4]))
        w=list(map(F,[2,1,2]))
        loss,arm,_=loss_envelope(a,w)
        self.assertEqual(arm,[F(1,2),F(1),F(-1)])
        self.assertEqual(loss,F(7,2))
        self.assertEqual(loss,independent_vertex_loss(a,w))

    def test_a_pure_conserved_functional_has_no_adversarial_loss(self):
        w=list(map(F,[4,1,7]))
        self.assertEqual(loss_envelope([F(3,2)*x for x in w],w)[0],0)

    def test_random_rational_signed_gradients_against_exact_vertex_oracle(self):
        r=Random(9766)
        for n in range(1,8):
            for trial in range(15):
                a=[F(r.randrange(-28,29),r.randrange(1,17)) for _ in range(n)]
                w=[F(r.randrange(1,23),r.randrange(1,25)) for _ in range(n)]
                self.assertEqual(loss_envelope(a,w)[0],independent_vertex_loss(a,w),(n,trial))


if __name__=='__main__':
    unittest.main()
