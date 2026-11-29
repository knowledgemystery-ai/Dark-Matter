import json
from pathlib import Path
import unittest

from one_to_two_both_massive_local_deficit_receipt import run


class LocalMomentDeficit(unittest.TestCase):
    def test_shape_flips_closed_endpoint_at_same_two_moments(self):
        p=Path(__file__).parent/'results'
        r=run(p/'both-massive-local-deficit-moments-2026-11-29',p)
        self.assertEqual(r,json.loads((p/'one-to-two-both-massive-local-deficit-moments-2026-11-29.json').read_bytes()))
        for a in r['cases']:
            f=a['initial']['seed']
            self.assertAlmostEqual(f['final_N'],f['old_N'],places=14)
            self.assertAlmostEqual(f['final_energy'],f['old_energy'],places=14)
            for b in a['cases']:
                for c in b['cases']:
                    self.assertLess(abs(c['relative_to_uniform_deficit_cold']),.006)
                    self.assertLess(c['compare_zero_deficit_like_bath']['bulk_relative'],.002)
                    fin=c['clocks'][-1]['rates']
                    self.assertGreater(fin['net_cold'],0)
                    self.assertLess(fin['induced_cold'],0)
                    if b['mode']=='closed':self.assertLess(c['compare_zero_deficit_like_bath']['cold_base_rate'],0)
