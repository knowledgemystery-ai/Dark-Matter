"""Keep strict cuts and support-only conclusions separate from interpolation."""
import json
import unittest
from pathlib import Path

import numpy as np

from one_to_two_q_first_subshell_cdf_bounds import interval


class CdfBounds(unittest.TestCase):
    def test_off_edge_interval_adds_only_the_ambiguous_shell(self):
        edge=np.array([0.,1.,2.,3.])
        mass=np.array([.25,.5,.25])
        self.assertEqual(interval(edge,mass,1.),(.25,.25))
        self.assertEqual(interval(edge,mass,1.9),(.25,.75))
        self.assertEqual(interval(edge,mass,0.),(0.,0.))
        self.assertEqual(interval(edge,mass,3.),(1.,1.))

    def test_only_outer_three_cuts_have_verified_increases(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-subshell-cdf-bounds-2026-11-29.json'
        r=json.loads(p.read_bytes())
        for row in r['pair_order_certified_without_subshell_assumption']:
            self.assertEqual([x['increase_has_disjoint_bounds'] for x in row['cuts']],[False,True,True,True])
            self.assertEqual([x['decrease_has_disjoint_bounds'] for x in row['cuts']],[False]*4)
