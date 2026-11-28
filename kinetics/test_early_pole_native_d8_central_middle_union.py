import unittest

from early_pole_native_d8_central_middle_union import add


class TestContiguousNetBoxes(unittest.TestCase):
    def test_propagate_without_discarding_cancellation(self):
        z,sign=add([.01,.03],[-.04,-.02])
        self.assertLess(z[0],0)
        self.assertGreater(z[1],0)
        self.assertEqual(sign,0)

    def test_widen_small_positive_arithmetic(self):
        z,s=add([.00001,.00003],[.0008,.0009])
        self.assertLess(z[0],.000811)
        self.assertGreater(z[1],.000929)
        self.assertEqual(s,1)

    def test_refuse_invalid_component_interval(self):
        with self.assertRaisesRegex(ArithmeticError,'ordered'):
            add([1.,0.],[0.,1.])


if __name__=='__main__':
    unittest.main()
