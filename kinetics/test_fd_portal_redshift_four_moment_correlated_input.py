"""Verify anisotropy of the exact closure's local perturbation response."""
import json
from pathlib import Path
import unittest

import numpy as np
from fd_portal_redshift_four_moment_correlated_input import FOUR,PIN

DATA=Path(__file__).parent/'results'


class PortalCorrelatedInput(unittest.TestCase):
    def test_common_mode_cancellation_and_signed_witness(self):
        d=json.loads((DATA/'fd-portal-redshift-four-moment-correlated-input-2026-11-29.json').read_bytes())
        self.assertEqual(d['input_sha256'],[FOUR,PIN])
        for r in d['rules']:
            np.testing.assert_allclose(r['slopes'],r['finite_difference'],rtol=2e-5)
            a,b=(r['checks'][x] for x in ('common_scale','max_linear_box'))
            self.assertGreater(b['linear_slope'],60.)
            self.assertLess(a['linear_slope'],1.1)
            self.assertLess(abs(a['positive_one_percent']-r['nominal']),.012)
            self.assertLess(b['negative_one_percent'],.40)
            self.assertGreater(b['positive_one_percent'],1.72)
