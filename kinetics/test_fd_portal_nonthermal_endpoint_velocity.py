import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from fd_portal_nonthermal_endpoint_velocity import run


class TestEndpointVelocity(TestCase):
    def test_reproduction_and_free_redshift_identity(self):
        p=Path(__file__).parent/'results'
        a=json.loads((p/'fd-portal-terminal-velocity-2026-11-29.json').read_bytes())
        for mesh,f in a['files'].items():
            source=p/f
            end=run(source)
            np.testing.assert_allclose(end['free'],a['cases'][mesh]['free'],rtol=3e-14,atol=0)
            self.assertEqual(end['raw_sha256'],a['cases'][mesh]['raw_sha256'])
            h=2e-5
            x=end['terminal_expansion']
            with self.assertRaises(ValueError):
                run(source,x-h)
            forward=run(source,x+h)
            far=run(source,x+2*h)
            for key in ('free','finite_increment'):
                self.assertAlmostEqual(forward[key][0]/end[key][0],1.,places=14)
                slope=(-3*end[key][1]+4*forward[key][1]-far[key][1])/(2*h)
                self.assertAlmostEqual(slope/(-3*end[key][2]),1.,places=8)
