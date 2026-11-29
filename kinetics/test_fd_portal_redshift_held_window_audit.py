"""Check ranking changes across held observables and soft thresholds."""
import json
from pathlib import Path
import unittest

from fd_portal_redshift_held_window_audit import EXPECTED

DATA=Path(__file__).parent/'results'


class PortalHeldWindowAudit(unittest.TestCase):
    def test_no_uniform_closure_winner(self):
        r=json.loads((DATA/'fd-portal-redshift-held-window-audit-2026-11-29.json').read_bytes())
        self.assertEqual(r['input_sha256'],list(EXPECTED))
        self.assertLess(r['normalized_window_L1_cross_rule_error'],2e-8)
        rows=r['results']
        self.assertEqual(min(rows,key=lambda d:d['normalized_window_L1'][0])['fit'],'pressure')
        for j in (1,2,3):
            self.assertEqual(min(rows,key=lambda d:d['normalized_window_L1'][j])['fit'],'four')
        self.assertGreater(r['exact_soft_tail_kinetic']['32'],0.)
        self.assertLess(max(s['tail_kinetic_ratios']['32'] for s in rows),.37)
