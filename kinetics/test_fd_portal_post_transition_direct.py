"""Check accepted post-transition direct controls without rerunning both ODEs."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_post_transition_direct import EOS, SOURCE, run

DATA = Path(__file__).parent / 'results'


class PortalPostTransition(unittest.TestCase):
    def test_exact_restart_admission(self):
        with TemporaryDirectory() as folder:
            p = Path(folder)/'not-original'
            p.write_bytes(b'invalid checkpoint')
            with self.assertRaisesRegex(ValueError, 'Exact post-transition'):
                run(p,p)

    def test_finite_history(self):
        r = json.loads((DATA/'fd-portal-post-transition-direct-2026-11-29.json').read_bytes())
        self.assertEqual((r['eos_sha256'],r['input_sha256']),(EOS,SOURCE))
        self.assertLess(max(r['comparison']),2e-7)
        self.assertLess(max(r['independent_extensive_defect']),8e-8)
        self.assertLess(np.max(r['live_ledgers']),2e-7)
        self.assertLess(max(r['extensive_max_ledgers']),2e-7)
        u,z = np.array(r['live']),np.array(r['live_sources'])
        self.assertTrue(np.all(np.diff(u[:,1])<0.))
        self.assertTrue(np.all(z[:,1:]>0.))
        self.assertLess(u[-1,1],.05)
        self.assertGreater(u[-1,2],u[0,2])
        self.assertGreater(u[-1,7]-u[0,7],.015)
        self.assertLess(z[-1,0],z[0,0])
