"""Check the synthetic covariance choices and the diagonal control."""
import json
from pathlib import Path
import unittest

from fd_portal_redshift_soft_covariance_stress import FOUR,PIN

DATA=Path(__file__).parent/'results'


class PortalSoftCovariance(unittest.TestCase):
    def test_resolved_finite_stress(self):
        r=json.loads((DATA/'fd-portal-redshift-soft-covariance-stress-2026-11-29.json').read_bytes())
        self.assertEqual(r['exact_inputs'],[FOUR,PIN])
        self.assertLess(r['rule_tail_ratio_maximum_difference'],2e-8)
        for rule in r['rules']:
            a,b,c=rule['rows']
            self.assertEqual([x['prescribed_correlation'] for x in (a,b,c)],[-.9,0.,.9])
            self.assertAlmostEqual(b['nominal'],.951242357872,places=9)
            for x in (a,b,c):
                self.assertGreater(x['weak_generalized_gram'],0.)
                self.assertLess(x['opposed_corners'][0],x['common_corners'][0])
                self.assertGreater(x['opposed_corners'][1],x['common_corners'][1])
