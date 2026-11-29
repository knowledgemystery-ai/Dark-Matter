import json
from pathlib import Path
import unittest


class MomentFlow(unittest.TestCase):
    def test_thermal_shape_projection_is_closed_and_dynamically_distinct(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-moment-flow-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertLess(r['relative_late_timestep_change'],8e-7)
        for a in r['cases']:
            early,late=a['clocks']
            self.assertTrue(.999<early['moment_projected_over_closed']<1.)
            self.assertTrue(1.08<late['moment_projected_over_closed']<1.09)
            self.assertTrue(.10<late['recovered_fraction_of_closed_to_held']<.11)
            self.assertLess(max(a['absolute_closed_ledger_error']),2e-11)
            self.assertLess(a['terminal_projection_idempotence'],1e-14)
