import json
from pathlib import Path
import unittest

import numpy as np

from early_pole_native_cold_common_q2_ramp import DATE,bracketing,center,run


class CommonQ2Ramp(unittest.TestCase):
    def test_convex_bounds_bracket_a_nonendpoint_mixture(self):
        a,b,m=1.,5.,3.
        q=np.array([1.5,2.6,4.5])
        X=center(q,m)
        p=np.array([.2,.4,.4])
        lo,hi=bracketing(X[0],X[-1],p@X,m,a,b)
        G=(q*q-a*a)/(b*b-a*a)
        obs=np.array([p@G,p@((m+X)*G),p@(X*G)])
        self.assertTrue(np.all(lo<=obs))
        self.assertTrue(np.all(obs<=hi))

    def test_exact_bounds_and_explicit_centered_obstruction(self):
        r=Path(__file__).resolve().parent/'results'
        x=run(r)
        self.assertEqual(x,json.loads((r/f'early-pole-native-cold-common-q2-ramp-{DATE}.json').read_bytes()))
        self.assertTrue(all(q<.976 for q in x['whole_ratio_upper_number_total_and_centered'][:2]))
        self.assertTrue(1.0458<min(x['centered_uniform_contrast_rising_and_falling'])<1.046)
        self.assertTrue(all(d2>.05199 and d4<-.04633 for d2,d4 in x['centered_toy_relative_nets_D2_D4_by_mesh']))
