from fractions import Fraction as F
import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_d8_all_bands_corridor import CUTS, band_row, constrain


class AllBandsCorridor(unittest.TestCase):
    def test_exact_bounds_and_strict_signs(self):
        n = F(3)
        box = lambda b, d: np.array([[[b[0], d[0]]], [[b[1], d[1]]]], dtype=object)
        pos = band_row(box((F(1), F(2)), (F(1), F(2))), 0, 8, [0, 1], n)
        neg = band_row(box((F(8), F(9)), (F(1), F(2))), 0, 8, [1, 2], n)
        self.assertEqual(pos['held_net_exact'], ['1', '5'])
        self.assertEqual(neg['held_net_exact'], ['-6', '-2'])
        self.assertEqual(constrain([pos, neg], n)['shared_open_occupation_exact'], ['2', '4'])
        for edge, B, D in ((F(2), (F(1), F(2)), (F(1), F(2))),
                           (F(4), (F(8), F(9)), (F(1), F(2)))):
            with self.assertRaises(ArithmeticError):
                band_row(box(B, D), 0, 8, [0, 1], edge)

    def test_all_admitted_constraints_are_present_and_binding(self):
        p = Path(__file__).parent / 'results' / 'early-pole-native-d8-all-bands-corridor-2026-11-28.json'
        raw = json.loads(p.read_bytes())
        self.assertEqual(raw['q_band_edges'], CUTS)
        bands = list(map(list, zip(CUTS, CUTS[1:])))
        self.assertEqual([c['level'] for c in raw['chart_band_boxes']], [2, 4, 8])
        for chart in raw['chart_band_boxes']:
            expected = [(q, m) for q in bands for m in range(1 if chart['level'] == 2 else 3)]
            self.assertEqual([(r['q'], r['moment']) for r in chart['observations']], expected)
            for r in chart['observations']:
                lo, hi = map(F, r['held_net_exact'])
                self.assertTrue(0 < lo <= hi if r['held_sign'] == 1 else lo <= hi < 0)
        rows = [r for c in raw['chart_band_boxes'] for r in c['observations']]
        for w in raw['common_constant_windows']:
            chosen = [r for r in rows if r['moment'] < w['moment_count_up_to']]
            self.assertEqual(constrain(chosen, F(raw['nominal_occupation'])),
                             {k: v for k, v in w.items()
                              if k not in ('moment_count_up_to', 'width_as_fraction_of_whole_sign_window')})
            self.assertGreater(w['width_as_fraction_of_whole_sign_window'], 0)
            self.assertLess(w['width_as_fraction_of_whole_sign_window'], 1)
