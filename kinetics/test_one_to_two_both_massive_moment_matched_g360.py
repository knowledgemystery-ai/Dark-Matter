import json
from pathlib import Path
import unittest

from one_to_two_both_massive_moment_matched_g360_receipt import run


class HeldMomentMeshChallenge(unittest.TestCase):
    def test_exact_source_and_stable_bulk_contrast(self):
        p=Path(__file__).parent/'results'
        name='both-massive-moment-matched-g360-2026-11-29'
        s=run(p/name,p/'one-to-two-both-massive-moment-matched-2026-11-29.json')
        self.assertEqual(s,json.loads((p/f'one-to-two-{name}.json').read_bytes()))
        self.assertTrue(1.79<s['late_bulk_ratio_wide_to_alternate']<1.85)
        for a in s['results']:
            self.assertLess(a['time_paired_count_drift'],2e-5)
            for b in a['cases']:
                self.assertLess(abs(b['relative_late_N_to_G240']),.01)
                self.assertLess(b['clocks'][-1]['cold_N_q003'],7e-9)
