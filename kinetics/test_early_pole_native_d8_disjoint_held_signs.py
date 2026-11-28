import json
from pathlib import Path
import unittest

from early_pole_native_d8_disjoint_held_signs import DATE,run


class DisjointHeldSigns(unittest.TestCase):
    def test_same_weighted_observed_occupation_only(self):
        p=Path(__file__).resolve().parent/'results'
        t=run(p)
        self.assertEqual(t,json.loads((p/f'early-pole-native-d8-disjoint-held-signs-{DATE}.json').read_bytes()))
        self.assertEqual([z['upper_weighted']['signs'] for z in t['charts']],[[-1]*3]*3)
        x,y=t['common_pattern_corridors']
        self.assertLess(x['strict_n_interval'][0],y['strict_n_interval'][0])
        self.assertEqual(x['strict_n_interval'][1],y['strict_n_interval'][1])
        self.assertEqual(y['upper_limit_level_moment_span'][:2],[8,0])
