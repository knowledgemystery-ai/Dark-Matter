import json
from pathlib import Path
import unittest


class FlavorBlindDirectionTest(unittest.TestCase):
    def test_rank_and_positive_weight_controls(self):
        p=Path(__file__).parent/'results'/'fd-portal-flavor-blind-direction-2026-11-29.json'
        a=json.loads(p.read_bytes())
        for s in a['states']:
            for r in s['rows']:
                self.assertLess(r['exact_snapshot_max_relative_difference'],1e-12)
                self.assertTrue(all(min(w)>.19 for w in r['weight_vectors']))
        self.assertFalse(a['states'][0]['resolved_relative_to_rule_change'])
        self.assertTrue(a['states'][2]['resolved_relative_to_rule_change'])
        self.assertEqual(a['all_two_state_designs'],66)
        b=a['best_two_states_under_this_row_normalization']
        self.assertGreater(b['minimum_singular'],.6)
        self.assertLess(b['observed_refinement_operator_norm'],1e-7)
