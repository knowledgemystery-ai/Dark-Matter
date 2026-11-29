import json
from pathlib import Path
import unittest

from one_to_two_both_massive_closed_grid360_receipt import run


class ClosedHeavyRefinement(unittest.TestCase):
    def test_small_signed_rate_and_positive_interval(self):
        p=Path(__file__).parent/'results'
        r=run(p/'both-massive-closed-g360-2026-11-29',p)
        self.assertEqual(r,json.loads((p/'one-to-two-both-massive-closed-g360-2026-11-29.json').read_bytes()))
        for a in r['cases']:
            for z in a['rows']:
                self.assertGreater(min(z['interior_projected_direct_total_rates']),0)
                v,w,x=z['late_projected_direct_total_rates']
                self.assertLess(max(v,w),0)
                self.assertGreater(x,0)
                self.assertGreater(z['support_only_cold_change_interval'][0],0)
                self.assertTrue(.996<z['closed_over_same_held']<.999)
