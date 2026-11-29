"""Check the exact restart, matching and independent frozen shape comparison."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_redshifted_shape_vs_fd import EOS,PIN,run

DATA=Path(__file__).parent/'results'


class PortalRedshiftedShape(unittest.TestCase):
    def test_admission(self):
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'wrong'
            p.write_bytes(b'wrong checkpoint')
            with self.assertRaisesRegex(ValueError,'Exact live'):
                run(p,p)

    def test_closure_and_replacement_are_different(self):
        p=DATA/'fd-portal-redshifted-shape-vs-fd-2026-11-29.json'
        j=json.loads(p.read_bytes())
        self.assertEqual((j['prior_sha256'],j['eos_sha256']),(PIN,EOS))
        self.assertLess(j['order_error'],2e-6)
        first,*others=j['rows']
        np.testing.assert_allclose(first['frozen_over_fitted'],1.,rtol=0,atol=2e-12)
        for r in j['rows']:
            self.assertLess(r['moment_match_error'],2e-12)
            self.assertGreaterEqual(r['fractional_entropy_gain_fd'],-2e-11)
        last=others[-1]
        self.assertGreater(last['common_bath_kinetic_energy_over_frozen'],1.18)
        self.assertLess(abs(last['frozen_over_fitted'][1][1]-1.),.015)
        self.assertLess(last['frozen_over_common_bath'][1][1],.9)
