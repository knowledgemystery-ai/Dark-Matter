import json
from pathlib import Path
import unittest


class GibbsReference(unittest.TestCase):
    def test_stationary_interior_is_distinct_from_cold_transient(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-gibbs-reference-2026-11-29.json'
        rows=json.loads(p.read_bytes())['cases']
        self.assertEqual([r['positive_events'] for r in rows],[32204,45598,81046])
        for r in rows:
            self.assertAlmostEqual(r['chemical_potential_donor'],-r['chemical_potential_scalar'])
            self.assertLess(r['event_balance_relative_gross_max'],4e-15)
            self.assertLess(r['independent_free_energy_gap_error'],4e-13)
            self.assertGreater(r['archived_to_stationary_cold_N'],2.5e6)
            self.assertTrue(.014<r['fractional_gap_dissipated']<.015)
