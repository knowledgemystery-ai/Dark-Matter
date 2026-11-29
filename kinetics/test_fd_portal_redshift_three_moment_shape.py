"""Check that the third conserved moment helps without fixing every window."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_redshift_speed_response import INPUTS
from fd_portal_redshift_three_moment_shape import run

RESULTS=Path(__file__).parent/'results'


class PortalThreeMomentShape(unittest.TestCase):
    def test_third_moment_improves_held_tail(self):
        d=json.loads((RESULTS/'fd-portal-redshift-three-moment-shape-2026-11-29.json').read_bytes())
        self.assertEqual(d['input_sha256'],list(INPUTS))
        two,three=d['two_and_three_over_exact']
        self.assertLess(two,.45)
        self.assertGreater(three,.86)
        self.assertLess(three,.88)
        exact=np.array(d['exact_first_order_delta'])
        self.assertGreater(exact[2,0],0.)
        for r in d['rules']:
            p=np.array(r['predicted'])
            self.assertLess(p[2,0],0.)
            np.testing.assert_allclose(p.sum(axis=0),exact.sum(axis=0),rtol=0.,atol=2e-11)
            self.assertGreater(r['parameters_before'][1],0.)
            self.assertGreater(r['parameters_after'][1],0.)

    def test_requires_exact_inputs(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'wrong'
            p.write_bytes(b'not the expected source')
            with self.assertRaisesRegex(ValueError,'Exact speed'):
                run(p,p,p,p)
