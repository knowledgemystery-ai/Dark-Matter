import json
from pathlib import Path
import unittest

from one_to_two_both_massive_moment_matched_receipt import run


class TwoDonorMoments(unittest.TestCase):
    def test_same_seed_moments_and_cold_events_distinct_late_flow(self):
        p=Path(__file__).parent/'results'
        z=run(p/'both-massive-moment-matched-2026-11-29',p)
        self.assertEqual(z,json.loads((p/'one-to-two-both-massive-moment-matched-2026-11-29.json').read_bytes()))
        a,b=z['results']
        self.assertEqual(a['initial']['initial_rates']['net_cold'],b['initial']['initial_rates']['net_cold'])
        for packet in a,b:
            f=packet['initial']['seed']
            self.assertAlmostEqual(f['final_N'],f['old_N'],places=14)
            self.assertAlmostEqual(f['final_energy'],f['old_energy'],places=14)
        for x,y in zip(a['cases'],b['cases'],strict=True):
            u,v=x['cases'][-1],y['cases'][-1]
            self.assertGreater(u['clocks'][-1]['N']/v['clocks'][-1]['N'],1.75)
            self.assertLess(u['clocks'][-1]['cold_N_q003'],1e-8)
            self.assertGreater(u['late_source_cold_mid_warm'][1]['induced'],.05)
            self.assertLess(v['late_source_cold_mid_warm'][1]['induced'],0)
