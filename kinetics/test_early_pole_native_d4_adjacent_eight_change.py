from fractions import Fraction as F
import json
from pathlib import Path
import unittest


class EarlierD4LocalChange(unittest.TestCase):
    def test_full_pair_preserves_the_earlier_local_gain(self):
        r=Path(__file__).parent/'results'/'early-pole-native-d4-adjacent-eight-change-2026-11-28.json'
        a=json.loads(r.read_bytes())
        d2,d4=a['old_chart_levels']
        self.assertEqual(d2['inside_joined_band_panel_counts'],[[17,0,0]]*3)
        self.assertEqual(d4['inside_joined_band_panel_counts'],[[14,0,27]]*3)
        self.assertEqual(d4['by_half_signs'],[[1,1,1],[-1,-1,-1]])
        x,=d4['adjacent_shared_windows']
        self.assertEqual(x['finite_scalar_bins'],[24,24])
        self.assertEqual(x['moment_signs_in_left_right'],[1,-1])
        self.assertGreater(x['q_edges'][1],a['exact_partition_boundary'])
        lo,hi=map(F,x['exact_occupation_interval'])
        self.assertLess(lo,F(a['common_held_n']))
        self.assertGreater(hi,F(a['common_held_n']))


if __name__=='__main__':
    unittest.main()
