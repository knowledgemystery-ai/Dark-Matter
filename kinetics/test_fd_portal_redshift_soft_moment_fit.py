"""Check the synthetic bias-spread tradeoff independently of the report."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fd_portal_redshift_soft_moment_fit import FOUR,PIN,run

DATA=Path(__file__).parent/'results'


class PortalSoftMomentFit(unittest.TestCase):
    def test_softening_reduces_corner_spread_but_changes_nominal(self):
        r=json.loads((DATA/'fd-portal-redshift-soft-moment-fit-2026-11-29.json').read_bytes())
        self.assertEqual(r['input_sha256'],[FOUR,PIN])
        self.assertLess(r['rule_tail_ratio_maximum_difference'],2e-8)
        for rule in r['rules']:
            d={x['strength']:x for x in rule['records']}
            self.assertGreater(d[0]['worst_tested_absolute_error'],.43)
            self.assertLess(d[1]['worst_tested_absolute_error'],.24)
            self.assertLess(d[10]['nominal'],.87)
            for x in d[0]['samples']:
                self.assertLess(max(abs(v) for v in x['soft_relative_offset']),1e-7)

    def test_exact_input_required(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'wrong';p.write_bytes(b'invalid')
            with self.assertRaisesRegex(ValueError,'exact four-moment'):
                run(p,p)
