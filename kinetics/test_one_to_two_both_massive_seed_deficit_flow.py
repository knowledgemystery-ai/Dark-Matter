import json
from pathlib import Path
import unittest

from one_to_two_both_massive_seed_deficit_receipt import run


class DeficitFlowBound(unittest.TestCase):
    def test_initial_and_final_sign_differ(self):
        p=Path(__file__).parent/'results'
        a=run(p/'both-massive-seed-deficit-flow-2026-11-29',p)
        self.assertEqual(a,json.loads((p/'one-to-two-both-massive-seed-deficit-flow-2026-11-29.json').read_bytes()))
        x,y=a['seed_deficits']
        self.assertFalse(x['initial_local_gain_permitted'])
        self.assertTrue(y['initial_local_gain_permitted'])
        for z in (x,y):
            for m in z['cases']:
                for r in m['rows']:
                    self.assertGreater(r['seed']['positive_event_count'],0)
                    late=r['clocks'][-1]['rates']
                    self.assertGreater(late['net_cold'],0)
                    self.assertLess(late['induced_cold'],0)
                    self.assertEqual(late['cold_positive_event_count'],0)
                    self.assertLess(r['late_N_relative_to_99'],.01)
