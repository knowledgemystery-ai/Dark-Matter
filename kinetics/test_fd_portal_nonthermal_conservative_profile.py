from hashlib import sha256
import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from fd_portal_nonthermal_conservative_profile import audit


class TestConservativeProfile(TestCase):
    def test_terminal_affine_counterexample_and_physical_fallback(self):
        p=Path(__file__).parent/'results'
        r=json.loads((p/'fd-portal-nonthermal-conservative-profile-2026-11-29.json').read_bytes())
        for k,f in r['source_files'].items():
            name=p/f
            self.assertEqual(sha256(name.read_bytes()).hexdigest(),r['compressed_source_sha256'][k])
            v=audit(name)
            for got,want in zip((v['frozen'],*v['finite']),
                                (r['cases'][k]['frozen'],*r['cases'][k]['finite']),strict=True):
                self.assertEqual(got['violated_pivots'],[64.])
                self.assertLess(got['attempted_affine_minimum'],0.)
                self.assertGreater(got['monotonic_background_interval_lower'],0.)
                self.assertLess(got['monotonic_background_interval_upper'],1.)
                self.assertLess(got['fallback_normalized_kinetic_defect'],4e-15)
                np.testing.assert_allclose(got['reconstructed'],want['reconstructed'],rtol=1e-13)
