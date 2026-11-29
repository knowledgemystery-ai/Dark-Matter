"""Regression gates for lower-EOS-window direct gross and signed pair rates."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_final_window_gross_number import EOS, PIN, run

DATA = Path(__file__).parent/'results'


class PortalLastFiniteWindow(unittest.TestCase):
    def test_restart_admission(self):
        with TemporaryDirectory() as t:
            p = Path(t)/'mismatched'
            p.write_bytes(b'not accepted')
            with self.assertRaisesRegex(ValueError,'exact supported'):
                run(p,p)

    def test_direct_positive_reverse_and_net_ledger(self):
        r = json.loads((DATA/'fd-portal-final-window-gross-number-2026-11-29.json').read_bytes())
        self.assertEqual((r['prior_sha256'],r['eos_sha256']),(PIN,EOS))
        x,z=np.asarray(r['live']),np.asarray(r['pointwise'])
        self.assertEqual((len(x),len(z)),(129,129))
        self.assertLess(np.max(r['state_cross_rule']),2e-7)
        self.assertLess(np.max(r['ledgers']),2e-7)
        self.assertLess(max(r['extensive_max_defects']),8e-8)
        self.assertLess(max(r['extensive_ledgers']),2e-7)
        self.assertEqual(r['extensive_matched_outputs'],len(x))
        self.assertGreater(min(r['pointwise_uniform_box']['minimum_margins']),.08)
        self.assertLess(max(r['passive_gross_replay']['independent_difference']),2e-8)
        self.assertTrue(all(q>0. for q in r['passive_gross_replay']['integrated']))
        self.assertLess(np.max(r['quadrature_and_mesh_errors']),1e-8)
        self.assertTrue(np.all(z[:,:2]>0.))
        self.assertTrue(np.all(z[:,:2]<=(1.+2e-8)*z[:,2:4]))
        np.testing.assert_allclose(z[:,0]-z[:,1],z[:,4],rtol=2e-12,atol=1e-17)
        self.assertTrue(np.all(np.diff(x[:,1])<0.))
        self.assertGreater(x[-1,1],.010)
        self.assertLess(x[-1,1],.012)
        self.assertAlmostEqual(float(x[-1,7]-x[0,7]),r['net_count_ledger'],places=14)
