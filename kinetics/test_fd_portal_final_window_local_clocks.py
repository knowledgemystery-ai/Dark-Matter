"""Test the local late complex pair and explicit separation from finite drift."""
import json
from pathlib import Path
import unittest

import numpy as np

from fd_portal_final_window_local_clocks import EOS,LIVE_CORE

DATA=Path(__file__).parent/'results'


class PortalFinalWindowClocks(unittest.TestCase):
    def test_late_pairs_are_complex_and_damped_locally(self):
        j=json.loads((DATA/'fd-portal-final-window-local-clocks-2026-11-29.json').read_bytes())
        self.assertEqual((j['eos_sha256'],j['exact_trajectory_core_sha256']),(EOS,LIVE_CORE))
        self.assertEqual(len(j['rows']),33)
        self.assertLess(j['count_quadrature_difference'],2e-8)
        self.assertGreater(j['net_log_count_gain'],max(j['mode_rate_integrals']))
        for u in j['rows']:
            R=np.asarray(u['rates_over_H'])+1j*np.asarray(u['imaginary_rates_over_H'])
            Z=np.linalg.eigvals(-np.asarray(u['local_density_jacobian']))
            np.testing.assert_allclose(np.sort_complex(R),np.sort_complex(Z),rtol=1e-12)
            self.assertLess(u['discriminant_normalized'],0.)
            self.assertGreater(min(R.real),0.)
            self.assertLess(R.imag[0],0.)
            self.assertGreater(R.imag[1],0.)
            self.assertLess(max(u['mesh_and_step_relative']),7e-5)
