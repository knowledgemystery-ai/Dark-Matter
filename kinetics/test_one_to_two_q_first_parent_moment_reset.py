import json
from pathlib import Path
import unittest


class ParentMomentReset(unittest.TestCase):
    def test_shape_only_recovery_and_matched_moments(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-moment-reset-2026-11-29.json'
        d=json.loads(p.read_bytes())['cases']
        self.assertEqual([x['steps'] for x in d],[8000,16000])
        for x in d:
            self.assertEqual(x['active_parent_cells'],195)
            self.assertLess(x['active_number_energy_relative_error'],1e-14)
            self.assertTrue(.17<x['total_parent_swap_gap_recovered_by_shape_only']<.18)
            self.assertTrue(.17<x['cold_parent_swap_gap_recovered_by_shape_only']<.18)
