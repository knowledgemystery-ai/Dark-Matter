from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_upper_balanced_smooth_switch import BUMP, KNOTS, TUBE, moment, shape


class ExactBalancedSwitch(unittest.TestCase):
    def test_polynomial_exact_geometric_integral(self):
        self.assertEqual(moment([(F(0),F(1)),(F(2),F(1))]),F(8,3))
        self.assertEqual(moment([(F(0),F(0)),(F(1),F(1))]),F(4,15))
        self.assertEqual(moment([(F(0),F(0)),(F(1),F(1))],0),F(1,2))

    def test_shared_rational_balance_and_replayed_switches(self):
        f=Path(__file__).parent/'results'/'early-pole-native-d8-upper-balanced-smooth-switch-2026-11-28.json'
        a=json.loads(f.read_bytes())
        b=F(a['fractional_bump_height'])
        self.assertEqual(TUBE*moment(KNOTS)+b*moment(BUMP),0)
        self.assertTrue(abs(b)<F(1,1000000)<TUBE)
        self.assertLess(KNOTS[-1][0],BUMP[0][0])
        self.assertEqual(shape(BUMP[1][0],BUMP),1)
        for m,z in enumerate(a['by_mesh'],1):
            self.assertEqual(z['mesh'],m)
            self.assertEqual(len(z['switches']),3)
            self.assertTrue(z['conserved_witness_net']<0 and z['original_net']<0)
            self.assertLess(abs(z['conserved_witness_net']/z['original_net']-1),7e-6)


if __name__=='__main__':
    unittest.main()
