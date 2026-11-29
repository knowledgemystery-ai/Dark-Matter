import json
from pathlib import Path
import unittest


class RefinedCrosses(unittest.TestCase):
    def receipt(self,name):
        p=Path(__file__).parent/'results'/f'one-to-two-{name}-2026-11-29.json'
        return json.loads(p.read_bytes())

    def test_uniform_late_time_pair(self):
        r=self.receipt('q-first-refined-uniform')
        self.assertEqual(r['receiving_shells'],480)
        self.assertLess(r['relative_timestep_change'],5e-7)
        self.assertTrue(.00873<r['records'][-1]['generated']<.00874)

    def test_same_nodes_cold_negative_and_total_positive(self):
        r=self.receipt('massive-donor-90-g240')
        self.assertLess(r['temporal_late_change'],3e-6)
        self.assertEqual(len({v['exact_event_sha256'] for v in r['cases']}),1)
        for v in r['cases']:
            self.assertTrue(.05<v['relative_change_to_G180']<.06)
            self.assertTrue(all(a<0 for a in v['late_cold_rates_projected_and_direct']))
            self.assertGreater(v['late_total_slope'],0)
            self.assertLess(v['relative_cold_number_change'],-.007)

    def test_closing_parent_changes_refinement_response(self):
        r=self.receipt('q-first-taper-live')
        self.assertLess(r['relative_timestep_change'],3e-7)
        for x in r['cases']:
            self.assertTrue(.51<x['closed_over_held_taper']<.53)
            self.assertTrue(.95<x['interaction_ratio']<.96)
            self.assertLess(abs(x['closed_clocks_with_ledgers'][-1]['closed_energy_difference']),2e-14)
