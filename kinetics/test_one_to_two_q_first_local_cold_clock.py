import json
from pathlib import Path
import unittest


class LocalColdClock(unittest.TestCase):
    def test_positive_but_receiving_sensitive_number_slopes(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-local-cold-clock-2026-11-29.json'
        rows=json.loads(p.read_bytes())['cases']
        b=[x['cuts'][1] for x in rows]
        for x in b:
            self.assertEqual(x['q_cut'],.003)
            self.assertGreater(x['signed_boundary_allocation_slope_lower'],.5)
            self.assertAlmostEqual(x['fractional_instantaneous_dN_dtGamma'],x['direct_event_number_slope'],places=5)
        self.assertGreater(b[0]['instantaneous_log_derivative'],3*b[2]['instantaneous_log_derivative'])
