"""Check the local production envelope and conditional finite interval receipt."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fd_portal_positive_tail_budget import PIN, mb_pair, run

DATA = Path(__file__).parent / 'results'


class PortalPositiveTailBudget(unittest.TestCase):
    def test_two_invariant_orders(self):
        for T in (.010,.020,.035,.050,.1455005):
            a = mb_pair(T,24)
            b = mb_pair(T,40)
            self.assertGreater(a[0],0.)
            self.assertGreater(b[1],0.)
            self.assertLess(abs(a[0]/b[0]-1.),1e-8)

    def test_receipt_groups_are_explicitly_conditional(self):
        p = DATA / 'fd-portal-positive-tail-budget-2026-11-29.json'
        result = json.loads(p.read_bytes())
        self.assertEqual(result['source_sha256'],PIN)
        self.assertIn('heat throughout', result['needs'])
        self.assertGreater(result['local_positive_number_slope_ceiling'],result['local_live_slope'])
        row = result['intervals'][1]
        self.assertEqual((row['low_T'],row['high_T']),(.01,.05))
        self.assertLess(row['conditional_budget_per_original_count'],8.64e-4)
        self.assertGreater(row['conditional_budget_per_original_count'],8.63e-4)

    def test_exact_reference_required(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / 'wrong'
            p.write_bytes(b'incorrect checkpoint')
            with self.assertRaisesRegex(ValueError, 'exact EOS'):
                run(p,p)
