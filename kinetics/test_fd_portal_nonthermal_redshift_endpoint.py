import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from fd_portal_nonthermal_redshift_endpoint import audit


class TestEndpointRedshift(TestCase):
    def test_archived_early_late_separation(self):
        root=Path(__file__).parent/'results'
        r=json.loads((root/'fd-portal-nonthermal-velocity-redshift-2026-11-29.json').read_bytes())
        for k,files in r['source_files'].items():
            v=audit(*(root/f for f in files))
            for field in ('total_redshift_only_relative','total_late_collision_relative_at_common_scale'):
                np.testing.assert_allclose(r['cases'][k][field],v[field],rtol=1e-10,atol=1e-14)
            self.assertEqual(v['total_redshift_only_relative'][0],0.)
            self.assertLess(v['total_redshift_only_relative'][2],-.18)
            self.assertGreater(v['total_late_collision_relative_at_common_scale'][2],3e-6)
