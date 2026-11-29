import json
from pathlib import Path
import unittest


class FiniteBoostVariance(unittest.TestCase):
    def test_finite_attribution_is_not_fixed_by_invariant_pole_dominance(self):
        p=Path(__file__).parent/'results'/'fd-portal-finite-null-boost-variance-2026-11-29.json'
        a=json.loads(p.read_bytes())
        for z in a['cases']:
            for r in z['roots']:
                self.assertAlmostEqual(r['fixed_invariant_within_fraction']+r['between_invariant_mean_fraction'],1.0,places=9)
                self.assertAlmostEqual(r['direct_nonzero_current']/r['finite_variance_prediction'],1.,places=7)
                self.assertLess(r['max_observed_refinement_fraction_difference'],1e-8)
        x,y=[r['roots'][0] for r in a['cases'][-2:]]
        self.assertTrue(.55<x['fixed_invariant_within_fraction']<.57)
        self.assertTrue(.88<y['fixed_invariant_within_fraction']<.90)
