import json
from pathlib import Path
import unittest

from one_to_two_both_massive_closed_seed_g360_receipt import run


class G360ClosedSeedChallenge(unittest.TestCase):
    def test_refined_closed_warm_contrast_and_cold_sign(self):
        p=Path(__file__).parent/'results'
        data=run(p/'both-massive-closed-seed-g360-2026-11-29',p)
        self.assertEqual(data,json.loads((p/'one-to-two-both-massive-closed-seed-g360-2026-11-29.json').read_bytes()))
        self.assertTrue(1.78<data['wide_to_alternate_closed_G360_bulk']<1.9)
        for a in data['cases']:
            for q in a['rows']:
                self.assertLess(q['direct_cold_rate_no_perturbation_360'],0)
                self.assertGreater(q['clocks'][-1]['direct_cold_rate_q003'],0)
            if a['seed'] in ('wide','alternate'):
                self.assertLess(a['rows'][-1]['clocks'][-1]['cold_N_q003'],1e-8)
