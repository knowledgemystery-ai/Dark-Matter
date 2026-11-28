import json
from pathlib import Path
import unittest

import numpy as np

from fd_portal_entropy_segmented_clock_budget import DATE,area_certificate


class SegmentedBudget(unittest.TestCase):
    def test_axis_certificate_encloses_exact_diagonal_optimum(self):
        H=np.diag([-5.,-4.])
        R=np.array([np.diag([4.,.5]),np.diag([2.,3.])])
        z=area_certificate(H,R,[2.,1.5])
        a,b=z['clock_area_interval']
        self.assertLessEqual(a,.5)
        self.assertGreaterEqual(b,.5)
        self.assertLess(b-a,1e-8)
        self.assertLess(z['certificate_eigenvalue'],0.)

    def test_two_conflicting_directions_and_congruence(self):
        H=-np.eye(2)
        R=np.array([np.diag([2.,.1]),np.diag([.1,2.])])
        a=area_certificate(H,R,[1.,1.])
        T=np.array([[2.,1.],[.3,.9]])
        b=area_certificate(T.T@H@T,np.array([T.T@r@T for r in R]),[1.,1.])
        for z in (a,b):
            lo,hi=z['clock_area_interval']
            self.assertLessEqual(lo,2*1.1/2.1+2e-15)
            self.assertGreaterEqual(hi,2*1.1/2.1-2e-15)
            self.assertLess(hi-lo,1e-8)
            self.assertGreaterEqual(z['active_cuts'],2)

    def test_saved_eight_knobs(self):
        root=Path(__file__).resolve().parent/'results'
        p=root/f'fd-portal-entropy-segmented-clock-budget-{DATE}.json'
        x=json.loads(p.read_bytes())
        self.assertEqual(len(x['edges']),9)
        for row in x['rows']:
            self.assertEqual(len(row['suppression']),8)
            self.assertTrue(all(0.<=h<=1. for h in row['suppression']))
            self.assertLess(row['certificate_eigenvalue'],0.)
            self.assertLess(row['normalized_area_certification_gap'],2e-8)
            self.assertLess(row['ratio_to_two_piece_hot_only_interval'][1],1.)
