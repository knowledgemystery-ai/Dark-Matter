import json
from pathlib import Path
import unittest


class ClosedGibbs(unittest.TestCase):
    def test_all_invariants_and_chemical_relation(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-closed-gibbs-2026-11-29.json'
        rows=json.loads(p.read_bytes())['comparison']
        self.assertEqual([r['parent_shells'] for r in rows],[144,216])
        for r in rows:
            self.assertLess(r['relative_invariant_error'],3e-15)
            self.assertLess(r['event_stationary_gross_error'],1e-14)
            self.assertAlmostEqual(r['mu_scalar_over_finalT']+r['mu_donor_over_finalT'],r['mu_parent_over_finalT'])
            self.assertTrue(.91<r['temperature_over_initial']<.92)
            self.assertTrue(.06<r['stationary_N_scalar']<.061)
            self.assertLess(r['stationary_N_below_q003'],1.2e-9)
