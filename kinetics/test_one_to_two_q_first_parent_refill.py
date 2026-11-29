import json
from pathlib import Path
import unittest


class Refill(unittest.TestCase):
    def test_time_pair_occupied_capacities_and_external_conservation(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-refill-2026-11-29.json'
        j=json.loads(p.read_bytes())
        self.assertLess(j['late_timestep_change'],1.5e-6)
        for x in j['cases']:
            self.assertLess(max(x['terminal_absolute_budget_errors']),1e-14)
            late=x['obs'][-1]
            self.assertGreater(late['external_parent_number'],0)
            self.assertGreater(late['external_parent_energy'],0)
            self.assertTrue(.38<late['fraction_of_closed_to_held_gap_recovered']<.39)
