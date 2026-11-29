"""Fail-closed input and independent rational pair-ledger controls."""
from fractions import Fraction as Q
import random
import unittest
import numpy as np
from fd_portal_pair_projection_core import (
    project, deposit, factorized_parent_defect, convex_step_coefficients,
)


def rational_oracle(p, f, ea, eb, up, down):
    """Enumerate subevents using exact rational arithmetic, not NumPy projection."""
    pop = [[Q(0) for _ in p] for _ in range(2)]
    grid, parent, excluded, bound = ([Q(0), Q(0)] for _ in range(4))
    def brackets(e):
        if not p[0] <= e <= p[-1]:
            return []
        for i in range(len(p)-1):
            if p[i] <= e <= p[i+1]:
                return [(i, (p[i+1]-e)/(p[i+1]-p[i])),
                        (i+1, (e-p[i])/(p[i+1]-p[i]))]
        raise AssertionError(e)
    for a,b,u,d in zip(ea,eb,up,down,strict=True):
        aa,bb=brackets(a),brackets(b)
        if not aa or not bb:
            excluded[0]+=u; excluded[1]+=d
            continue
        for i,wi in aa:
            for j,wj in bb:
                rates=(u*wi*wj*(1-f[i])*(1-f[j]),d*wi*wj*f[i]*f[j])
                for k,r in enumerate(rates):
                    pop[k][i]+=r; pop[k][j]+=r
                    grid[k]+=r*(p[i]+p[j]); parent[k]+=r*(a+b)
                    bound[k]+=r*(abs(p[i]-a)+abs(p[j]-b))
    return (*pop, grid, excluded, parent, bound)


def case():
    return [np.array(x,dtype=float) for x in (
        [.2,.4,.8], [.1,.2,.4], [.15,.31,.45], [.17,.28,.24],
        [1.,2.,3.], [2.,3.,4.], [1.,2.,3.])]


class TestProjectionContract(unittest.TestCase):
    def test_invalid_shared_inputs(self):
        variants = [
            (0,[.2,-.1,.8]), (0,[.2,1.1,.8]), (0,[.2,np.nan,.8]),
            (0,[.2,.4]), (1,[.1,.35,.2,.4]), (1,[.1,.2,.2]),
            (1,[.1,np.inf,.4]), (2,[.15,np.nan,.45]),
            (3,[.17,-.28,.24]), (4,[1.,-2.,3.]), (5,[2.,np.inf,4.]),
            (4,[1.]), (2,[[.15,.31,.45]]),
        ]
        for index,value in variants:
            args=case(); args[index]=np.asarray(value)
            for fn in (deposit,factorized_parent_defect,convex_step_coefficients):
                with self.subTest(index=index,value=value,fn=fn.__name__):
                    with self.assertRaises(ValueError):
                        fn(*args[:6] if fn is not convex_step_coefficients else args)

    def test_invalid_volumes(self):
        for value in ([1,0,3],[1,-2,3],[1,np.nan,3],[1]):
            args=case(); args[-1]=np.asarray(value)
            with self.subTest(value=value), self.assertRaises(ValueError):
                convex_step_coefficients(*args)

    def test_public_project(self):
        for values,pivots in (([.15],[.1,.2,.2]),([np.nan],[.1,.2]),
                              ([.15],[.3,.2]),([-.1],[0,.2])):
            with self.subTest(values=values,pivots=pivots), self.assertRaises(ValueError):
                project(values,pivots)
        ok,(l,r),(wl,wr)=project([0.,.125,.5],[.1,.2,.4])
        np.testing.assert_array_equal(ok,[False,True,False])
        np.testing.assert_allclose(wl+wr,1.)
        self.assertAlmostEqual(wl[1]*.1+wr[1]*.2,.125)

    def test_independent_exact_rational_ledgers(self):
        rng=random.Random(261129)
        for rep in range(24):
            p=[Q(i,32) for i in sorted(rng.sample(range(1,64),8))]
            f=[Q(rng.randrange(9),8) for _ in p]; f[0]=Q(0); f[-1]=Q(1)
            ea=[Q(rng.randrange(129),64) for _ in range(35)]+[p[0],p[-1],p[2]]
            eb=[Q(rng.randrange(129),64) for _ in range(35)]+[p[-1],p[0],p[2]]
            up=[Q(rng.randrange(17),8) for _ in ea]
            down=[Q(rng.randrange(17),8) for _ in ea]
            volumes=[Q(i+1,8) for i in range(len(p))]
            args=[np.asarray(x,float) for x in (f,p,ea,eb,up,down,volumes)]
            expected=rational_oracle(p,f,ea,eb,up,down)
            observed=deposit(*args[:6])
            for x,y in zip(observed,expected,strict=True):
                np.testing.assert_allclose(x,np.asarray(y,float),rtol=2e-14,atol=2e-14)
            exact=np.asarray([a-b for a,b in zip(expected[2],expected[4])],float)
            defect,sharp=factorized_parent_defect(*args[:6])
            np.testing.assert_allclose(defect,exact,rtol=2e-13,atol=2e-14)
            self.assertTrue(np.all(np.abs(defect)<=sharp+2e-14))
            self.assertTrue(np.all(sharp<=observed[5]+2e-14))
            a,b=convex_step_coefficients(*args)
            np.testing.assert_allclose((1-args[0])*a,observed[0]/args[-1],rtol=2e-14,atol=2e-14)
            np.testing.assert_allclose(args[0]*b,observed[1]/args[-1],rtol=2e-14,atol=2e-14)
            h=.9/max(np.max(a+b),1.)
            nxt=(1-h*(a+b))*args[0]+h*a
            self.assertTrue(np.all((nxt>=0)&(nxt<=1)))

    def test_empty_and_outside_are_not_errors(self):
        args=case(); args[2:6]=[np.array([]) for _ in range(4)]
        for result in deposit(*args[:6]):
            self.assertTrue(np.all(result==0))
        args=case(); args[2]=np.array([.5,.6,.7])
        fwd,rev,grid,untracked,parent,bound=deposit(*args[:6])
        np.testing.assert_array_equal(untracked,[6.,9.])
        for result in (fwd,rev,grid,parent,bound):
            self.assertTrue(np.all(result==0))


if __name__ == '__main__':
    unittest.main()
