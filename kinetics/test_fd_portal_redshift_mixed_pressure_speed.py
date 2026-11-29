"""Check the endpoints and nonmonotone held-tail response of the mixture."""
import json
from pathlib import Path
import unittest

from fd_portal_redshift_mixed_pressure_speed import INPUTS, SPEED

DATA=Path(__file__).parent/'results'


class PortalMixedMoment(unittest.TestCase):
    def test_nonmonotone_tail_and_held_moments(self):
        r=json.loads((DATA/'fd-portal-redshift-mixed-pressure-speed-2026-11-29.json').read_bytes())
        self.assertEqual(r['exact_inputs'],list(INPUTS[:2]+SPEED+(INPUTS[-1],)))
        self.assertLess(r['cross_rule_difference'],2e-8)
        a,b,c,d,e=r['rows']
        self.assertAlmostEqual(a['speed_ratio'],1.,places=10)
        self.assertAlmostEqual(e['pressure_ratio'],1.,places=10)
        self.assertLess(b['held_tail_ratio'],a['held_tail_ratio'])
        self.assertGreater(c['held_tail_ratio'],1.)
        self.assertLess(d['held_tail_ratio'],c['held_tail_ratio'])
        self.assertLess(c['speed_ratio'],.98)
