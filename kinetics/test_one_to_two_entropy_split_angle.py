import json
from pathlib import Path
import unittest

import numpy as np
from one_to_two_entropy_split_angle import quadrature


class AngularResolution(unittest.TestCase):
    def test_normalization_and_first_two_moments(self):
        for i in (1,2):
            mu,w=quadrature(i)
            self.assertEqual(len(mu),i*120)
            self.assertTrue(np.all(np.diff(mu)>0) and np.min(w)>0)
            self.assertAlmostEqual(float(sum(w)),2,places=13)
            self.assertAlmostEqual(float(np.dot(w,mu)),0,places=13)
            self.assertAlmostEqual(float(np.dot(w,mu**2)),2/3,places=13)

    def test_exact_angle_control_and_peak_concentration(self):
        d='2026-11-28';p=Path(__file__).parent/'results'
        def file(s):return json.loads((p/f'one-to-two-entropy-angle-{s}-{d}.json').read_bytes())
        a=file('analytic')['rows'][0]['relative_error_global_split_ladder']
        self.assertLess(a[0],-.65)
        self.assertLess(abs(a[1]),.015)
        self.assertLess(abs(a[2]),.005)
        w=file('initial-ray')['grids']
        self.assertGreater(w[0]['peak_gain_per_occupation']/w[2]['peak_gain_per_occupation'],4)
        self.assertLess(abs(w[0]['positive_scalar_slope_weight']/w[2]['positive_scalar_slope_weight']-1),.001)
        u=file('receipt')['curves']
        self.assertTrue(all(x['relative_clock_spread']<1e-5 for x in u))
        self.assertTrue(all(x['finest_over_global']<.025 for x in u[1:]))
