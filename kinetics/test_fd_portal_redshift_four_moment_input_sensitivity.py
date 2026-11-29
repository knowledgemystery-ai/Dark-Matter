"""Verify the analytic pressure sensitivity against independent endpoint refits."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fd_portal_redshift_four_moment_input_sensitivity import FOUR,PIN,run

DATA=Path(__file__).parent/'results'


class PortalFourMomentSensitivity(unittest.TestCase):
    def test_one_percent_input_stress(self):
        r=json.loads((DATA/'fd-portal-redshift-four-moment-input-sensitivity-2026-11-29.json').read_bytes())
        self.assertEqual(r['input_sha256'],[FOUR,PIN])
        self.assertLess(r['maximum_rule_difference'],2e-8)
        for row in r['rules']:
            a,_,m,_,b=row['cases']
            self.assertAlmostEqual(m['tail_over_direct'],row['nominal_tail_ratio'],places=10)
            self.assertGreater(a['tail_over_direct'],1.38)
            self.assertLess(b['tail_over_direct'],.74)
            self.assertLess(abs(row['relative_pressure_error_slope_of_tail_ratio']-row['local_central_difference']),1e-4)

    def test_input_lock(self):
        with TemporaryDirectory() as t:
            d=Path(t)/'unknown';d.write_bytes(b'unpinned')
            with self.assertRaisesRegex(ValueError,'exact four-moment'):
                run(d,d)
