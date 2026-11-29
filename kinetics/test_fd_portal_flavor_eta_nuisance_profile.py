"""Regression for known, shared and probe-specific fugacity assumptions."""
import json
from pathlib import Path
import unittest

import numpy as np

from fd_portal_flavor_eta_nuisance_profile import run

DATA = Path(__file__).with_name('results')


class PortalEtaNuisanceProfile(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = run(DATA / 'fd-portal-nonlinear-nullclines-2026-11-27.json.gz')

    def test_local_rank_depends_on_nuisance_structure(self):
        a = self.result
        self.assertEqual(a['shared_eta']['three']['rank'], 6)
        self.assertEqual(a['three_probes_profiled']['rank'], 3)
        self.assertEqual(a['all_six']['rank'], 5)
        self.assertEqual(len(a['five_probe_designs']), 6)
        self.assertTrue(all(row['rank'] == 5 for row in a['five_probe_designs']))
        np.testing.assert_allclose(a['all_six']['fine_singular'], a['all_six']['singular'], rtol=1e-7)

    def test_finite_profile_replays_weak_tangent(self):
        a = self.result
        s = a['all_six']['singular'][-1]
        self.assertAlmostEqual(a['exact_linear_profile'], s, places=12)
        self.assertGreater(a['unprofiled_linear']/s, 3000)
        for q in a['nonlinear']:
            for z in q['signs']:
                self.assertLess(abs(z['residual_norm']/q['step']/s-1), .002)
                self.assertGreater(z['no_profile_norm']/z['residual_norm'], 3000)

    def test_saved_controls(self):
        saved = json.loads((DATA / 'fd-portal-flavor-eta-nuisance-profile-2026-11-29.json').read_bytes())
        self.assertEqual(saved.keys(), self.result.keys())
        np.testing.assert_allclose(saved['all_six']['singular'], self.result['all_six']['singular'], rtol=1e-8)
        np.testing.assert_allclose(saved['weakest_direction'], self.result['weakest_direction'], rtol=1e-7)
