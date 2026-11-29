import json
from pathlib import Path
import unittest


class LiveParent(unittest.TestCase):
    def test_exact_held_parent_balance_and_closed_capacities(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-live-parent-static-2026-11-29.json'
        r=json.loads(p.read_bytes())['results']
        self.assertEqual([x['parent_shells'] for x in r],[96,144,216])
        for a in r:
            self.assertEqual(a['positive_events'],45598)
            self.assertLess(a['source_held_parent_max_relative_gross_difference'],4e-15)
            self.assertLess(a['equilibrium_relative_gross_residual'],6e-15)
            self.assertLess(max(a['signed_boundary_relative_moment_defects']),3e-15)
            self.assertGreater(a['limited_step_fraction'],.3)
            self.assertLess(max(a['limited_step_absolute_moment_defects']),6e-13)
        self.assertLess(abs(r[-1]['seed_parent_number_rel_error']),.001)
