from fractions import Fraction as F
import json
from pathlib import Path
import unittest
from early_pole_native_six_band_within_contrast import observed, within


class WithinContrast(unittest.TestCase):
    def test_original_gross_extrema_are_accumulated_without_signed_cancellation(self):
        a=[[[3,1,2]],[[4,1,3]]]
        b=[[[4,2,2]],[[3,2,1]]]
        self.assertEqual(observed(a,b,0,0),(F(6),F(8)))
        self.assertEqual(observed(a,b,0,1),(F(2),F(4)))

    def test_strict_relative_contrast_cap(self):
        x=[((F(2),F(2)),(F(1),F(1)))]
        y=[((F(3),F(3)),(F(1),F(1)))]
        r=within(x,y,0)
        self.assertEqual(r['relative_max_min_strict_upper_exact'],'4/3')
        self.assertEqual(r['at_trial_max_old_over_new_gain_exact'],'106/197')
        with self.assertRaises(ArithmeticError):
            within(x,y,0,trial=F(4,3))

    def test_real_six_band_limits(self):
        p=Path(__file__).parent/'results'/'early-pole-native-six-band-within-contrast-2026-11-28.json'
        r=json.loads(p.read_bytes())
        self.assertEqual(r['test_ratio'],'103/100')
        self.assertEqual(len(r['verified']),4)
        for w in r['verified']:
            self.assertEqual(w['limiting_band'],[1e-6,3e-6])
            self.assertEqual(len(w['cap_by_band_exact']),6)
            self.assertGreater(F(w['relative_max_min_strict_upper_exact']),F(103,100))
            self.assertLess(F(w['at_trial_max_old_over_new_gain_exact']),1)
