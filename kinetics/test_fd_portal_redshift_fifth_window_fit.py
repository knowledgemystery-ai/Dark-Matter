"""Protect the fitted/held distinction and positive asymptotic decay."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fd_portal_redshift_fifth_window_fit import FOUR, PIN, run

DATA=Path(__file__).parent/'results'


class PortalFifthWindowFit(unittest.TestCase):
    def test_local_targets_do_not_certify_other_windows(self):
        d=json.loads((DATA/'fd-portal-redshift-fifth-window-fit-2026-11-29.json').read_bytes())
        self.assertEqual(d['exact_inputs'],[FOUR,PIN])
        self.assertLess(d['maximum_ratio_rule_difference'],2e-8)
        for rule in d['rules']:
            for j,f in enumerate(rule['fits']):
                self.assertAlmostEqual(f['tail_ratios'][j],1.,places=8)
                self.assertGreater(f['asymptotic_slope_per_q'],0.)
            self.assertLess(rule['fits'][1]['tail_ratios'][3],.48)
            self.assertLess(rule['fits'][2]['tail_ratios'][3],.75)
            self.assertLess(rule['fits'][3]['tail_ratios'][2],.82)
            self.assertLess(rule['fits'][3]['asymptotic_slope_per_q'],.6*rule['four_slope'])

    def test_exact_input_guard(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'invalid';p.write_bytes(b'not the reference')
            with self.assertRaisesRegex(ValueError,'exact four-moment'):
                run(p,p)
