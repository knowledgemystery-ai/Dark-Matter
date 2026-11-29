"""Protect the exact two-moment totals and additional speed diagnostic."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fd_portal_redshift_speed_response import INPUTS,run

RESULTS=Path(__file__).parent/'results'


class PortalRedshiftSpeedResponse(unittest.TestCase):
    def test_speed_increment_distinct_from_same_moment_refit(self):
        r=json.loads((RESULTS/'fd-portal-redshift-speed-response-2026-11-29.json').read_bytes())
        self.assertEqual(r['exact_inputs'],list(INPUTS))
        self.assertGreater(r['background_mean_speed_squared'],0.)
        self.assertLess(r['background_mean_speed_squared'],1.)
        self.assertGreater(r['direct_mean_speed_squared_increment'],0.)
        self.assertGreater(r['fd_over_direct_increment'],1.70)
        self.assertLess(r['fd_over_direct_increment'],1.71)
        a,b=r['fd_refit_mean_speed_squared_increments']
        self.assertAlmostEqual(a,b,places=11)

    def test_invalid_source_fails_before_fitting(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'wrong'
            p.write_bytes(b'not pinned')
            with self.assertRaisesRegex(ValueError,'Exact speed'):
                run(p,p,p,p)
