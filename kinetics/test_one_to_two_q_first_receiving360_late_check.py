import json
from pathlib import Path
import unittest


class Later360(unittest.TestCase):
    def test_positive_local_growth_distinct_from_stationarity(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-receiving360-late-check-2026-11-29.json'
        r=json.loads(p.read_bytes())
        c=r['local_cold_clock']['cuts'][1]
        self.assertEqual(c['q_cut'],.003)
        self.assertGreater(c['signed_boundary_allocation_slope_lower'],.44)
        self.assertGreater(r['candidate_gibbs']['archived_to_stationary_cold_N'],4e6)
        self.assertLess(r['candidate_gibbs']['fractional_gap_dissipated'],.016)
