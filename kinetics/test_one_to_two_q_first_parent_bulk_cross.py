import json
from pathlib import Path
import unittest


class ParentBulkCross(unittest.TestCase):
    def test_same_state_cross_has_positive_nonadditive_effects(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-parent-bulk-cross-2026-11-29.json'
        j=json.loads(p.read_bytes())
        for x in j['cases']:
            for channel in ('total_rate_effects','cold_rate_effects'):
                r=x[channel]
                n=r['number_initial_at_fixed_current_energy']
                e=r['energy_initial_at_fixed_current_number']
                z=r['interaction']
                self.assertTrue(n>e>0)
                self.assertTrue(.02<z<.04)
                self.assertAlmostEqual(n+e+z,r['full_two_moment_gap'])
            self.assertLess(max(y['relative_moment_error'] for y in x['combinations']),1e-13)
