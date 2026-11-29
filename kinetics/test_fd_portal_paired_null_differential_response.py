"""Check accepted direct null-curve controls and their exact input provenance."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from fd_portal_iso_heat_number_response import run as run_heat
from fd_portal_iso_number_heat_response import PIN, run as run_number

DATA = Path(__file__).parent / 'results'


class PortalPairedNullResponse(unittest.TestCase):
    def test_admission(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / 'invalid'
            path.write_bytes(b'invalid archive')
            for run in (run_number, run_heat):
                with self.subTest(reducer=run.__module__):
                    with self.assertRaisesRegex(ValueError, 'exact finite-force archive'):
                        run(path)

    def test_number_null_resolved(self):
        name = 'fd-portal-iso-number-heat-response-2026-11-29.json'
        d = json.loads((DATA / name).read_bytes())
        self.assertEqual(d['input_sha256'], PIN)
        self.assertEqual(len(d['tests']), 6)
        for case in d['tests']:
            self.assertLess(case['mesh_error'], 5e-6)
            for rule in case['rules']:
                self.assertEqual([m['mode'] for m in rule['modes']], ['common','dark_only'])
                for m in rule['modes']:
                    self.assertLess(max(m['root_derivative_control']), 4e-6)
                    self.assertLess(m['analytic_eta_disagreement'], 2e-6)
                common, dark = rule['modes']
                self.assertLess(dark['analytic_dark_disagreement'], 2e-6)
                self.assertLess(common['actual_over_frozen_secant'], -9)
                self.assertGreater(dark['conditional_over_fixed_eta_timelike'], 0.)
                self.assertLess(dark['conditional_over_fixed_eta_timelike'], .2)

    def test_heat_null_resolved(self):
        name = 'fd-portal-iso-heat-number-response-2026-11-29.json'
        d = json.loads((DATA / name).read_bytes())
        self.assertEqual(d['input_sha256'], PIN)
        self.assertEqual(len(d['results']), 6)
        for r in d['results']:
            self.assertLess(r['refinement_error'], 5e-6)
            for data in r['rules']:
                self.assertEqual([s['kind'] for s in data], ['heat_eta','combined_heat_eta'])
                for row in data:
                    self.assertLess(max(row['direct_errors']), 5e-6)
                    self.assertLess(row['conditional_over_fixed_eta_number'], 0.)
