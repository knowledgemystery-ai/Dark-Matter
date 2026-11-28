from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_upper_neutral_threshold import metrics


class FixedDonorThreshold(unittest.TestCase):
    def test_exact_decomposition(self):
        p=[(F(1),F(2),F(9),F(3),F(6),1,1),(F(2),F(2),F(6),F(3),F(3),1,1)]
        z,n=metrics(p,F(1,3),(F(2),F(12)))
        self.assertEqual(z['signed_number_thresholds']['rational'],['2/7','1/2'])
        self.assertEqual(z['max_relative_threshold_closure_from_angular_ratio'],0)
        self.assertEqual([x[1] for x in n],[F(1,21),F(-1,6)])
        self.assertEqual(z['relative_gap_to_formal_large_donor_limit']['rational'],['3/7','1/2'])
        self.assertRaisesRegex(ArithmeticError,'different native',metrics,[p[0],(p[1][0],F(20),*p[1][2:])],F(1,3))

    def test_exact_replayed_archive_within_bin_only(self):
        p=Path(__file__).parent/'results'/'early-pole-native-d8-upper-neutral-threshold-2026-11-28.json'
        a=json.loads(p.read_bytes())
        for chart in a['by_mesh']:
            self.assertGreater(chart['donor_max_over_min'],50)
            for q in chart['bins']:
                self.assertIn(q['finite_scalar_bin'],(26,27))
                self.assertEqual(q['strictly_increasing_threshold_sample_steps'],q['node_count']-1)
                self.assertEqual(q['strictly_decreasing_angular_ratio_sample_steps'],q['node_count']-1)
                self.assertTrue(0<F(q['sampled_threshold_secants']['rational'][0]))
                self.assertLess(q['max_relative_threshold_closure_from_angular_ratio'],5e-22)
                self.assertLess(F(q['relative_gap_to_formal_large_donor_limit']['rational'][1]),F('8e-8'))
                self.assertLess(F(q['relative_interchanging_fixed_donors_on_same_node_bounds']['rational'][1]),F('8e-8'))


if __name__=='__main__':
    unittest.main()
