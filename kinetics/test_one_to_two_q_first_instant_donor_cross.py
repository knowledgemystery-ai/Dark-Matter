"""Verify the signed donor difference at held scalar state, not over the trajectory."""
import json
from pathlib import Path
import unittest


class DonorCross(unittest.TestCase):
    def test_early_small_late_large_in_both_event_families(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-instant-donor-cross-2026-11-29.json'
        r=json.loads(p.read_bytes())['cases']
        self.assertEqual([x['family'] for x in r],['qE2','qE2','split240','split240'])
        for a,b in zip(r[::2],r[1::2],strict=True):
            self.assertEqual([a['tGamma'],b['tGamma']],[.01,.02])
            self.assertGreater(a['actual_over_initial_donor_at_same_scalar'],.98)
            self.assertTrue(.16<b['actual_over_initial_donor_at_same_scalar']<.17)
            self.assertGreater(b['direct_q_lt_003_share_of_signed_delta'],.9998)
            for x in a,b:
                self.assertAlmostEqual(x['same_scalar_initial_donor_rate']+x['delta_due_to_current_donor'],
                                       x['instantaneous_actual_scalar_rate'])
