"""Regression of the two-bath calibration deconvolution and nonlinear witnesses."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_flavor_joint_temperature import PIN, run

DATA = Path(__file__).with_name('results')


class PortalJointTemperature(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run(DATA / 'fd-portal-nonlinear-nullclines-2026-11-27.json.gz')

    def test_rank_and_numerical_resolution(self):
        result = self.result
        self.assertTrue(result['pair_visible_only']['resolved_all_parameters'])
        self.assertEqual(result['pair_two_offsets']['rank_above_controls'], 4)
        self.assertFalse(result['pair_two_offsets']['resolved_all_parameters'])
        selected = result['selected']
        self.assertEqual(selected['indices'], [0, 1, 5])
        self.assertEqual(selected['rank_above_controls'], 5)
        self.assertGreater(selected['singular'][-1], 1.e5 * selected['refinement_norm'])
        np.testing.assert_allclose(selected['fine_singular'][-1], selected['singular'][-1], rtol=2e-7)

    def test_local_recovery_and_actual_alternatives(self):
        r = self.result
        np.testing.assert_allclose(r['recovering_parameters'], r['synthetic_parameters'], atol=2e-6)
        self.assertLess(r['joint_held_residual'], 1e-7)
        self.assertGreater(r['wrong_fixed_dark_residual'], 1e-2)
        for alternative in r['two_state_witnesses']:
            self.assertTrue(all(w > 0 for w in alternative['parameters'][:3]))
            self.assertLess(alternative['pair_residual'], 1e-8)
            self.assertGreater(alternative['extra_probe_residual'], .1)

    def test_exact_state_admission(self):
        with TemporaryDirectory() as tmp:
            source = Path(tmp) / 'wrong.gz'
            source.write_bytes(b'not the pinned archive')
            with self.assertRaisesRegex(ValueError, 'archived force'):
                run(source)

    def test_receipt_schema(self):
        saved = json.loads((DATA / 'fd-portal-flavor-joint-temperature-2026-11-29.json').read_bytes())
        self.assertEqual(self.result.keys(), saved.keys())
        self.assertEqual(saved['archived_input_sha256'], PIN)
        np.testing.assert_allclose(saved['selected']['singular'], self.result['selected']['singular'], rtol=1e-8)
        np.testing.assert_allclose(saved['recovering_parameters'], self.result['recovering_parameters'], atol=1e-8)
