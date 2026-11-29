import json
from pathlib import Path
import unittest


class LiveParentReset(unittest.TestCase):
    def test_positive_but_suppressed_same_state_slope(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-live-parent-reset-2026-11-29.json'
        r=json.loads(p.read_bytes())['cases']
        self.assertEqual([x['steps'] for x in r],[8000,16000])
        for a in r:
            self.assertTrue(.19<a['actual_over_restored_total']<.20)
            self.assertTrue(.19<a['actual_over_restored_cold']<.20)
            self.assertGreater(a['signed_change_share_from_direct_cold'],.9998)
            self.assertLess(a['independent_differential_residual'],1e-14)
