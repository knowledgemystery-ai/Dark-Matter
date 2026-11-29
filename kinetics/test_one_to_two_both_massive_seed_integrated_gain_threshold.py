import json
from pathlib import Path
import unittest

from one_to_two_both_massive_seed_integrated_gain_threshold import run


class IntegratedSeedThreshold(unittest.TestCase):
    def test_analytic_strictly_smaller_than_event_threshold(self):
        p=Path(__file__).parent/'results'/'one-to-two-both-massive-seed-integrated-gain-threshold-2026-11-29.json'
        r=run()
        self.assertEqual(r,json.loads(p.read_bytes()))
        for c in r['cases']:
            for a in c['checks']:
                self.assertLess(a['exact_integrated_Xi_threshold'],a['exact_event_cutoff'])
                self.assertAlmostEqual(a['exact_integrated_Xi_threshold'],a['largest_sampled_refined_xi'],places=8)
        a=r['cases'][1]['checks'][0]
        self.assertTrue(a['exact_integrated_Xi_threshold']<.98<a['exact_event_cutoff'])
