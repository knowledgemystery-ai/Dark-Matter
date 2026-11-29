import json
from pathlib import Path
import unittest


class LiveParentFlow(unittest.TestCase):
    def test_effect_at_matched_clocks_and_energy_reclosure(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-live-parent-flow-2026-11-29.json'
        r=json.loads(p.read_bytes())
        self.assertLess(r['relative_late_number_timestep_change'],1e-6)
        for trial in r['cases']:
            a,b=trial['clocks']
            self.assertTrue(.996<a['live_over_held']<1.)
            self.assertTrue(.54<b['live_over_held']<.55)
            self.assertLess(b['parent_net_number_fraction'],.01)
            self.assertLess(abs(b['closed_energy_difference']),1e-13)
            self.assertGreater(b['entropy_increase'],a['entropy_increase'])
            self.assertEqual(trial['gross_energy_limiter_fraction'],0.)
