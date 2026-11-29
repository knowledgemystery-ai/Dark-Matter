import json
from pathlib import Path
import unittest

from one_to_two_both_massive_seed_fugacity_threshold import run


class DeficitControl(unittest.TestCase):
    def test_exact_event_vs_integrated_deficit(self):
        p=Path(__file__).parent/'results'/'one-to-two-both-massive-seed-fugacity-threshold-2026-11-29.json'
        x=run()
        self.assertEqual(x,json.loads(p.read_bytes()))
        a,b,c=x['cases']
        self.assertTrue(0<b['exact_event_deficit_threshold']<b['exact_local_gain_deficit_threshold'])
        self.assertAlmostEqual(b['exact_local_gain_deficit_threshold'],.003075)
        self.assertAlmostEqual(c['exact_local_gain_deficit_threshold'],.005)
        for x in (a,b,c):
            self.assertFalse(x['probes'][-2]['positive_at_zero_q_limit'])
            self.assertTrue(x['probes'][-1]['positive_at_zero_q_limit'])
