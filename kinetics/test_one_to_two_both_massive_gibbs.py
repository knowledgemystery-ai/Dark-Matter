import json
from pathlib import Path
import unittest

from one_to_two_both_massive_gibbs import run


class DualMassGibbsTest(unittest.TestCase):
    def test_active_and_continuum_are_distinct(self):
        p=Path(__file__).parent/'results'
        r=run(p)
        self.assertEqual(r,json.loads((p/'one-to-two-both-massive-gibbs-2026-11-29.json').read_bytes()))
        for v in r['cases']:
            a=v['discrete'];b=v['untruncated_continuum_comparison']
            self.assertLess(a['mu_scalar'],0)
            self.assertLess(b['mu_scalar'],0)
            self.assertTrue(.0<a['fraction_initial_gap_dissipated']<.01)
            self.assertGreater(a['stationary_mean_q_T'],8*a['archived_mean_q_T'])
            self.assertGreater(b['scalar_N'],a['stationary_N'])
            self.assertLess(a['independent_gap_residual'],8e-14)
