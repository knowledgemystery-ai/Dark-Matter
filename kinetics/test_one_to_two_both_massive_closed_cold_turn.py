import json
from pathlib import Path
import unittest


class ClosedColdTurn(unittest.TestCase):
    def test_signed_rate_bracket_not_support_claim(self):
        p=Path(__file__).parent/'results'/'one-to-two-both-massive-closed-cold-turn-2026-11-29.json'
        r=json.loads(p.read_bytes())
        lo,hi=r['support_only_difference_interval']
        self.assertLess(lo,0)
        self.assertGreater(hi,0)
        for x in r['cases']:
            self.assertTrue(x['exact_endpoint_bitwise'])
            self.assertAlmostEqual(x['sampled_maximum']['tGamma'],.01965)
            self.assertLess(x['endpoint_minus_sampled_maximum'],0)
            for k in ('projected_derivative','direct_event_derivative'):
                a,b=x['brackets'][k]
                self.assertAlmostEqual(a,.01960)
                self.assertAlmostEqual(b,.01965)
                vals={z['tGamma']:z[k] for z in x['samples']}
                self.assertGreater(vals[a],0.)
                self.assertLess(vals[b],0.)
