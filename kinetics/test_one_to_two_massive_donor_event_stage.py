import json
from pathlib import Path
import unittest


class MassiveEventStage(unittest.TestCase):
    def test_quantum_and_paired_moment_gates_with_distinct_daughter_energy(self):
        p=Path(__file__).parent/'results'/'one-to-two-massive-donor-event-stage-2026-11-29.json'
        j=json.loads(p.read_bytes())['rows']
        self.assertEqual([a['events'] for a in j],[45598,29062,25660])
        for a in j:
            self.assertLess(a['common_beta_and_opposite_mu_relative_event_residual'],5e-15)
            self.assertLess(max(a['paired_number_and_energy_relative_residuals']),3e-16)
            self.assertGreater(a['limited_step_fraction'],.3)
            self.assertLess(max(a['limited_paired_and_energy_absolute_residual']),4e-13)
            self.assertLess(abs(a['receiver_cold_source_relative_error']),1e-4)
