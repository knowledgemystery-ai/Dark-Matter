from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_full_held_corridor import CUTS


class FullFiniteCorridor(unittest.TestCase):
    def test_strict_occupation_intersections_and_complete_support(self):
        p=Path(__file__).parent/'results'/'early-pole-native-d8-full-held-corridor-2026-11-28.json'
        a=json.loads(p.read_bytes());n=F(a['nominal_occupation'])
        self.assertEqual(a['exact_panel_piece_boundaries'],CUTS)
        self.assertEqual([x['panels_in_five_exact_bands'] for x in a['charts']],
                         [[10,10,7,2,16],[15,24,17,6,31],[34,52,30,8,38]])
        for u,lim in zip(a['constant_windows'],(0,2),strict=True):
            l,r=map(F,u['constant_open_occupation_exact'])
            self.assertLess(l,n);self.assertLess(n,r)
            self.assertEqual(u['lower_limiting_chart_moment'],[4,lim])
            self.assertEqual(u['upper_limiting_chart_moment'],[2,0])
            self.assertEqual(max(F(t['exact_neutral_occupation_bounds'][1])
                                 for b in a['charts'][1:] for t in b['observed_moments'][:u['moment_count_up_to']]),l)


if __name__=='__main__':
    unittest.main()
