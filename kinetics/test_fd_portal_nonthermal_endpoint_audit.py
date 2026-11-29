import json
from pathlib import Path
from unittest import TestCase
from fd_portal_nonthermal_endpoint_audit import audit


class TestEndpointAudit(TestCase):
    def test_archived_profiles_reconstruct(self):
        root=Path(__file__).parent/'results'
        r=json.loads((root/'fd-portal-nonthermal-endpoint-audit-2026-11-29.json').read_bytes())
        for name,f in zip(('256-16','512-32','1024-32'),r['case_files'],strict=True):
            x=audit(root/f)
            self.assertEqual(x,r['cases'][name])
            self.assertLess(abs(x['cases'][0]['pivot_vs_events'][0]),2e-12)
            self.assertLess(abs(x['cases'][0]['cell_constant_vs_pivot'][0]),2e-14)
        self.assertAlmostEqual(r['pivot_warm_fine_ratio'],.25,places=3)
