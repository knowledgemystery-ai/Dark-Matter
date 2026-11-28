"""Keep the signed-cancellation and direct-q accounting distinct."""
import json
import unittest
from pathlib import Path


class RateBudget(unittest.TestCase):
    def test_signed_budget_with_two_independent_charts(self):
        p = Path(__file__).parent/'results'/'one-to-two-fixed-bath-late-rate-budget-2026-11-28.json'
        cases = json.loads(p.read_bytes())['cases']
        self.assertEqual([(x['family'], x['tGamma']) for x in cases],
                         [('qE2', .01), ('qE2', .02), ('split240', .01), ('split240', .02)])
        for early, late in zip(cases[::2], cases[1::2], strict=True):
            a, b = early['all'], late['all']
            self.assertGreater(b['stable_net'], 40 * a['stable_net'])
            self.assertGreater(b['net_over_gross'], 0)
            self.assertLess(b['net_over_gross'], .003)
            self.assertGreater(b['stimulated'], b['inverse'])
            self.assertLess(b['stimulated']/b['inverse'], 1.01)
            bands = late['physics_q_bands']
            self.assertAlmostEqual(sum(x['stable_net'] for x in bands), b['stable_net'])
            self.assertGreater(sum(x['stable_net'] for x in bands[:2])/b['stable_net'], .98)
        self.assertLess(abs(cases[1]['all']['stable_net']/cases[3]['all']['stable_net']-1), .001)
