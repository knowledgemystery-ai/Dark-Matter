from itertools import combinations
from unittest import TestCase

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull

from fd_portal_pair_warm_hull import solve


class TestWarmHull(TestCase):
    def test_match_independent_polygon_and_linear_program(self):
        rng=np.random.default_rng(516)
        n=30
        r=rng.uniform(.3,1.9,(4,n))
        p=rng.uniform(.1,1.,(4,n)); p/=p.sum(axis=0)
        r/=np.sum(p*r,axis=0)
        g=rng.uniform(.45,1.6,(4,n))
        a,flag=solve(r,g,p,chunk=8)
        for k in range(n):
            D=np.stack((g[:,k],r[:,k]*g[:,k]))
            A=np.stack((np.ones(4),r[:,k],*D))
            f=linprog(np.zeros(4),A_eq=A,b_eq=np.ones(4),bounds=(0,None),method='highs')
            self.assertEqual(bool(flag[k]),f.success)
            if f.success:
                np.testing.assert_allclose(D@a[:,k],1.,atol=2e-13)
                continue
            verts=[]
            for i,j in combinations(range(4),2):
                h=(1-r[i,k])/(r[j,k]-r[i,k])
                if 0<=h<=1:
                    verts.append((1-h)*D[:,i]+h*D[:,j])
            v=np.array(verts)
            if len(v)>2:
                v=v[ConvexHull(v).vertices]
            nearest=10.
            for x,y in zip(v,np.roll(v,1,axis=0),strict=True):
                d=y-x
                t=np.clip((1-x)@d/(d@d),0,1)
                nearest=min(nearest,float(np.linalg.norm(x+t*d-1)))
            np.testing.assert_allclose(np.linalg.norm(D@a[:,k]-1),nearest,atol=1e-13)
        np.testing.assert_allclose(a.sum(axis=0),1.,atol=2e-14)
        np.testing.assert_allclose(np.sum(a*r,axis=0),1.,atol=2e-14)

    def test_equal_ratios_collinear(self):
        r=np.ones((4,2))
        g=np.array([[.5,1.2],[.7,1.5],[1.2,1.9],[1.5,2.]])
        a,ok=solve(r,g,np.full_like(r,.25),inverse_weight=4.)
        np.testing.assert_array_equal(ok,[True,False])
        np.testing.assert_allclose(np.sum(a*g,axis=0),[1.,1.2],atol=2e-14)
