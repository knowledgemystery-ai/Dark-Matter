import json
from pathlib import Path
import unittest

from one_to_two_both_massive_number_matched_seed_receipt import run


class NumberMatchedDualMass(unittest.TestCase):
    def test_cold_change_with_exact_same_seed_number(self):
        p=Path(__file__).parent/'results'
        a=run(p/'both-massive-number-matched-seed-2026-11-29',p)
        self.assertEqual(a,json.loads((p/'one-to-two-both-massive-number-matched-seed-2026-11-29.json').read_bytes()))
        f=a['fit']
        self.assertAlmostEqual(f['new_N'],f['old_N'],places=14)
        self.assertLess(f['new_energy'],f['old_energy'])
        for s in a['cases']:
            for v in s['cases']:
                self.assertTrue(.82<v['matched_vs_zero_mu95_bulk']<.86)
                self.assertLess(v['matched_vs_zero_mu95_cold'],.08)
                self.assertEqual(v['clocks'][-1]['rates']['cold_positive_event_count'],0)
