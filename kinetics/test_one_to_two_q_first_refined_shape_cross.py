import json
from pathlib import Path
import unittest


class RefinedShapeCross(unittest.TestCase):
    def test_support_order_and_positive_cold_rates(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-refined-shape-cross-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertEqual([x['receivers'] for x in r['cases']],[480,285])
        q={x['q']:x for x in r['support_cuts']}
        self.assertEqual(q[.001]['support_gap'],0.)
        self.assertGreater(q[.003]['support_gap'],.00019)
        self.assertTrue(0.<r['transport_W1_bounds'][0]<r['transport_W1_bounds'][1])
        for v in r['cases']:
            c=v['cold_chart_slopes'][1]
            self.assertGreater(c['fractional_instantaneous_dN_dtGamma'],.37)
            self.assertGreater(c['direct_event_number_slope'],.37)
            self.assertLess(v['stationary']['fractional_gap_dissipated'],.016)
