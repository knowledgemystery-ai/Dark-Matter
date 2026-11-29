import json
from pathlib import Path
import unittest

from one_to_two_both_massive_closed_receipt import run


class DualMassClosure(unittest.TestCase):
    def test_shape_changes_need_not_match_total(self):
        p=Path(__file__).parent/'results'
        result=run(p/'both-massive-closed-2026-11-29',p/'one-to-two-both-massive-fixed-flow-2026-11-29.json')
        self.assertEqual(result,json.loads((p/'one-to-two-both-massive-closed-2026-11-29.json').read_bytes()))
        a,b=result['rows']
        for q,r in zip(a['cases'],b['cases'],strict=True):
            q=q['rows'][-1];x,y=r['rows']
            self.assertTrue(.49<q['closed_over_held']<.51)
            self.assertTrue(.996<y['closed_over_held']<1)
            self.assertTrue(.78<y['closed_over_held_cold_N']<.81)
            self.assertLess(y['closed']['direct_cold_rate_q003'],0)
            self.assertGreater(y['held']['direct_cold_rate_q003'],0)
            self.assertGreater(y['closed']['cold_N_q003'],x['closed']['cold_N_q003'])
