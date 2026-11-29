"""Ensure the spectrum discrepancy survives matching and numerical refinement."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_redshift_moment_only_spectral_response import PERTURB,run

DATA=Path(__file__).parent/'results'


class PortalMomentOnlySpectralResponse(unittest.TestCase):
    def test_same_moment_totals_do_not_fix_windows(self):
        p=DATA/'fd-portal-redshift-moment-only-spectral-response-2026-11-29.json'
        a=json.loads(p.read_bytes())
        self.assertEqual(a['paired_perturbation_sha256'],PERTURB)
        self.assertLess(a['phase_space_rule_max_difference'],2e-9)
        t=np.array(a['prescribed_first_order_change'])
        for r in a['rules']:
            f=np.array(r['refitted_change'])
            np.testing.assert_allclose(f.sum(axis=0),t.sum(axis=0),rtol=0.,atol=2e-11)
            self.assertGreater(t[1,0],0.)
            self.assertLess(f[1,0],0.)
            self.assertLess(r['linear_vs_exact_fd_fit_difference'][0],4e-7)
        ratio=a['fd_fit_tail_q8_kinetic_change']/a['exact_tail_q8_kinetic_change']
        self.assertGreater(ratio,.43)
        self.assertLess(ratio,.45)

    def test_reject_incompatible_shape(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'wrong'
            p.write_bytes(b'not the pinned input')
            with self.assertRaisesRegex(ValueError,'exact first-order'):
                run(p,p)
