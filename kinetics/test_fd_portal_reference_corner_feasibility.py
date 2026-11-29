from unittest import TestCase

import numpy as np
from scipy.optimize import linprog

from fd_portal_reference_corner_feasibility import constrained_corners


class TestCorners(TestCase):
    def test_match_independent_linear_program(self):
        rng=np.random.default_rng(617)
        n=24
        r=rng.uniform(.2,2.1,(4,n))
        w=rng.uniform(.1,1.,(4,n)); w/=w.sum(axis=0)
        r/=np.sum(w*r,axis=0)
        g=rng.random(r.shape)
        t=rng.uniform(-.1,1.1,n)
        z,l,h=constrained_corners(r,g,t,w)
        for j in range(n):
            m=np.stack((np.ones(4),r[:,j]))
            lo=linprog(g[:,j],A_eq=m,b_eq=(1.,1.),bounds=(0,None),method='highs')
            hi=linprog(-g[:,j],A_eq=m,b_eq=(1.,1.),bounds=(0,None),method='highs')
            self.assertTrue(lo.success and hi.success)
            np.testing.assert_allclose([l[j],h[j]],[lo.fun,-hi.fun],atol=5e-14)
        np.testing.assert_allclose(z.sum(axis=0),1,atol=1e-14)
        np.testing.assert_allclose(np.sum(z*r,axis=0),1,atol=1e-14)
        np.testing.assert_allclose(np.sum(z*g,axis=0),np.clip(t,l,h),atol=1e-14)
        self.assertTrue(np.all(z>=0))

    def test_equal_reference_ratio_vertices(self):
        r=np.ones((4,1))
        p=np.full_like(r,.25)
        g=np.array([0.,.3,.6,1.])[:,None]
        w,lo,hi=constrained_corners(r,g,np.array([.75]),p)
        np.testing.assert_array_equal(lo,[0.])
        np.testing.assert_array_equal(hi,[1.])
        np.testing.assert_allclose(g[:,0]@w[:,0],.75)
