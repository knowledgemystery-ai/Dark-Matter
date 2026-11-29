"""Verify physical four-moment matching versus the independent held spectrum."""
import json
from pathlib import Path
import unittest

import numpy as np

from fd_portal_redshift_mixed_pressure_speed import INPUTS,SPEED

DATA=Path(__file__).parent/'results'


class PortalFourMoment(unittest.TestCase):
    def test_fit_matches_integrals_not_every_window(self):
        r=json.loads((DATA/'fd-portal-redshift-four-moment-shape-2026-11-29.json').read_bytes())
        self.assertEqual(r['input_sha256'],list(INPUTS[:2]+SPEED+(INPUTS[-1],)))
        d=np.array(r['measured_by_band'])
        for s in r['rules']:
            f=np.array(s['predicted_by_band'])
            np.testing.assert_allclose(f.sum(axis=0),d.sum(axis=0),atol=2e-11,rtol=0.)
            self.assertGreater(f[2,0],2*d[2,0])
            self.assertGreater(s['initial_basis_condition'],1e4)
            self.assertLess(s['orthogonalized_condition'],1.000001)
        self.assertGreater(r['recovered_q8_tail_ratio'],1.05)
        self.assertLess(r['recovered_q8_tail_ratio'],1.07)
