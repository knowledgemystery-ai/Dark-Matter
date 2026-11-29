import json
from pathlib import Path
import unittest


class MassiveClosedFlow(unittest.TestCase):
    def test_closed_massive_counts_and_negative_cold_late_sign(self):
        p=Path(__file__).parent/'results'
        for tag in (50,90):
            r=json.loads((p/f'one-to-two-massive-donor-closed-{tag}-2026-11-29.json').read_bytes())
            self.assertLess(r['late_temporal_change'],1.3e-5)
            for x in r['cases']:
                self.assertTrue(.50<x['matched_clocks'][-1]['closed_over_held']<.51)
                self.assertLess(max(x['closed_raw_budgets']),1e-14)
                self.assertGreater(x['late_closed_total_slope'],0.)
                a,b=x['cold_closed_number_endpoints']
                cold=[x['late_closed_cold_projected_slope'],x['late_closed_cold_direct_slope']]
                if tag==90:
                    self.assertTrue(all(v<0. for v in cold) and b<a)
                else:
                    self.assertTrue(all(v>0. for v in cold) and b>a)
