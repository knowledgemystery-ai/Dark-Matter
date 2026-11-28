import json
from pathlib import Path
import unittest

import numpy as np

from fd_portal_entropy_sided_clock_budget import DATE,certify,run


class SidedClockBudget(unittest.TestCase):
    def test_analytic_mixed_diagonal_example(self):
        H=np.diag([-5.,-4.]); R=np.diag([4.,.5]); S=np.diag([2.,3.])
        a=certify(H,R,S,[2.,1.5],[.25,.5])
        np.testing.assert_allclose(a['hot_over_cool_directional_per_clock_ratio_extrema'],[.125,1.5])
        self.assertAlmostEqual(a['lower_bound_from_supporting_direction'],.5)
        self.assertAlmostEqual(a['hot_only_cost_relative_to_cool_only'],2/3)

    def test_exact_saved_clock_budget_and_supporting_direction(self):
        p=Path(__file__).resolve().parent/'results'
        A=run(p)
        self.assertEqual(A,json.loads((p/f'fd-portal-entropy-sided-clock-budget-{DATE}.json').read_bytes()))
        for x in A['rows']:
            self.assertAlmostEqual(x['hot_only_cost_relative_to_cool_only'],.86152879937,places=9)
            self.assertAlmostEqual(x['supporting_direction_hot_over_cool_per_clock'],1.16072730328,places=9)
            self.assertAlmostEqual(x['hot_then_cool_axis_costs'][0],x['lower_bound_from_supporting_direction'])
