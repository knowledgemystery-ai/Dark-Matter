from fractions import Fraction as F
import json
from pathlib import Path
import unittest
from early_pole_native_six_band_normalized_order import compare, recover, run


class FullSixBandOrder(unittest.TestCase):
    def test_exact_recovery_from_both_sides_of_neutrality(self):
        for n in (F(1), F(10)):
            r = dict(neutrality_exact=['2','6'], held_net_exact=[str(2*n-12),str(4*n-8)])
            self.assertEqual(recover(r,n), ((F(8), F(12)), (F(2), F(4))))
        with self.assertRaises(ArithmeticError):
            recover(dict(neutrality_exact=['2','6'],held_net_exact=['0','16']),F(6))

    def test_ratio_and_exact_real_receipt(self):
        pair = ((F(1),F(1)),(F(2),F(2)))
        self.assertEqual(compare([pair],[((F(1),F(1)),(F(3),F(3)))]),[F(2,3)])
        path=Path(__file__).resolve().parent/'results'
        def p(name):
            return path/f'early-pole-native-{name}-2026-11-28.json'
        r=run(p('d8-all-bands-corridor'),p('d8-full-normalized-order'),
              p('lowest-d2d4-coefficient-boxes'),p('lowest-d8-coefficient-boxes'))
        self.assertEqual(r,json.loads(p('six-band-normalized-order').read_bytes()))
        for u in r['orderings']:
            self.assertEqual(u['limiting_band'],r['q_bands'][0])
            self.assertLess(F(u['maximum_old_over_new_normalized_gain_exact']),1)
            self.assertGreater(u['maximum_old_over_new_normalized_gain'],
                               u['previous_five_band_maximum'])
