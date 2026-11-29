import json
from pathlib import Path
import unittest

from one_to_two_both_massive_flow_receipt import run


class BothMassiveFlow(unittest.TestCase):
    def test_resolved_masses_and_signed_late_counts(self):
        p=Path(__file__).parent/'results'
        a=run(p/'both-massive-fixed-flow-2026-11-29',p/'one-to-two-massive-donor-adapted-grid-2026-11-29.json')
        self.assertEqual(a,json.loads((p/'one-to-two-both-massive-fixed-flow-2026-11-29.json').read_bytes()))
        u,v=a['cases']
        for i in (0,1):
            x=u['rows'][i];y=v['rows'][i]
            self.assertTrue(.998<x['count_ratios_to_massless_scalar'][-1]<1.001)
            self.assertTrue(.024<y['count_ratios_to_massless_scalar'][-1]<.027)
            self.assertLess(x['relative_cold_change'],0)
            self.assertGreater(y['relative_cold_change'],0)
            self.assertLess(x['clocks'][-1]['direct_cold_rate_q003'],0)
            self.assertGreater(y['clocks'][-1]['direct_cold_rate_q003'],0)
