import json
from pathlib import Path
import unittest


class MassiveClosed(unittest.TestCase):
    def test_three_ledgers_held_reduction_and_quantum_balance(self):
        p=Path(__file__).parent/'results'/'one-to-two-massive-donor-closed-static-2026-11-29.json'
        r=json.loads(p.read_bytes())['cases']
        self.assertEqual([x['ratio'] for x in r],[0.,.5,.9])
        for x in r:
            self.assertLess(x['held_parent_relative_event_difference'],3e-15)
            self.assertLess(x['common_fugacity_event_residual'],6e-15)
            self.assertLess(max(x['independent_derivative_relative_count_energy_errors']),1e-15)
            self.assertLess(max(x['limited_step_absolute_count_energy_errors']),4e-13)
            self.assertGreater(x['stressed_limiter_fraction'],.3)
