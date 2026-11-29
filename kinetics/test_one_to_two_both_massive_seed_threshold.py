import json
from pathlib import Path
import unittest

from one_to_two_both_massive_seed_threshold import run


class FiniteScalarSeedTest(unittest.TestCase):
    def test_threshold_limits_and_reverse_coordinate_check(self):
        r=run()
        p=Path(__file__).parent/'results'/'one-to-two-both-massive-seed-threshold-2026-11-29.json'
        self.assertEqual(r,json.loads(p.read_bytes()))
        a,b,c=(r['cases'][k] for k in ('0.001','0.01','0.05'))
        self.assertTrue(9e5<a['threshold_limit']['gain_per_width']<1e6)
        self.assertEqual(b['threshold_limit']['gain_per_width'],0)
        self.assertEqual(c['threshold_limit']['gain_per_width'],0)
        self.assertTrue(all(x['kinematic_bound_excludes_positive_gain'] for x in c['cases']))
        self.assertLess(c['threshold_limit']['zero_q_gain'],0)
        for i in (a,b,c):
            for x in i['cases']:
                self.assertLess(max(x['number_check_relative_errors']),3e-6)
            self.assertLess(i['cases'][-1]['scalar_fixed_coupling_width_ratio'],i['cases'][-2]['scalar_fixed_coupling_width_ratio'])
            self.assertTrue(all(0<x['cold_q001_fraction']<1 for x in i['cases']))
