"""Regression for cancellation in a fully supported massive-daughter energy cell."""
from decimal import Decimal, localcontext
import math
import unittest

import numpy as np
from scipy.integrate import quad

from massive_daughter_bath import allowed_area


def oracle_full(elo,ehi,rlo,rhi,x,m):
    """Exact represented-input Decimal check; convex boundary gives full area."""
    with localcontext() as ctx:
        ctx.prec=100
        L,H,a,b,X,M=map(Decimal.from_float,map(float,(elo,ehi,rlo,rhi,x,m)))
        K=(X*X-M*M)/2
        def boundary(r):
            return K/(2*r)+M*M*r/(2*K)
        if max(boundary(a),boundary(b))>L:
            raise ValueError('not a full rectangle')
        return float((H-L)*(b-a))


class TestFullArea(unittest.TestCase):
    def test_one_ulp_massive(self):
        lo=.05; hi=math.nextafter(lo,math.inf)
        for m in (1e-7,.001,.03):
            with self.subTest(m=m):
                gold=oracle_full(lo,hi,.1,.2,.1,m)
                self.assertGreater(gold,0.)
                self.assertEqual(allowed_area(lo,hi,.1,.2,.1,m),gold)

    def test_one_ulp_massless(self):
        lo=.05; hi=math.nextafter(lo,math.inf)
        self.assertEqual(allowed_area(lo,hi,.1,.2,.1,0.),oracle_full(lo,hi,.1,.2,.1,0.))

    def test_widths_and_scales(self):
        for x,m,lo,r0,r1 in ((.1,.001,.05,.1,.2),(5.,.05,2.,5.,10.),(.1,0.,.05,.1,.2)):
            for w in (1e-5,1e-10,1e-14,0.):
                hi=lo+w if w else math.nextafter(lo,math.inf)
                gold=oracle_full(lo,hi,r0,r1,x,m)
                with self.subTest(x=x,m=m,w=w):
                    self.assertTrue(math.isclose(float(allowed_area(lo,hi,r0,r1,x,m)),gold,rel_tol=2e-15))

    def test_broadcast_and_grazing(self):
        x,m=.1,.001
        elo=np.array([.05,.1,.2])[:,None]; ehi=np.nextafter(elo,np.inf)
        r0=np.array([.1,.2,.3])[None,:];r1=r0+.1
        got=allowed_area(elo,ehi,r0,r1,x,m)
        gold=np.array([[oracle_full(elo[i,0],ehi[i,0],r0[0,j],r1[0,j],x,m)
                        for j in range(3)] for i in range(3)])
        np.testing.assert_array_equal(got,gold)
        # Clearly disjoint, and both lower and upper grazing cases: compare
        # independent integral in r, rather than the primitive difference.
        x,m=1.,.4; K=(x*x-m*m)/2
        for L,H,a,b in ((.45,.5,.01,.02),(.45,.7,.1,.5),(.45,.7,2.,4.),(.45,.7,.1,4.)):
            f=lambda r:max(H-max(L,K/(2*r)+m*m*r/(2*K)),0.)
            roots=[]
            for E in (L,H):
                p=math.sqrt((E-m)*(E+m));roots.extend((K/(E+p),K*(E+p)/(m*m)))
            expected=quad(f,a,b,points=[z for z in roots if a<z<b],epsabs=1e-13)[0]
            self.assertAlmostEqual(float(allowed_area(L,H,a,b,x,m)),expected,places=12)

    def test_boundary_not_promoted_to_full(self):
        # r lower boundary is in the interior of this finite cell. The
        # rectangle overestimate is substantial; a partial cell is not full.
        for m in (0.,.03,.07):
            x=.1; K=(x*x-m*m)/2; L=max(.075,m);H=.09
            p=math.sqrt((L-m)*(L+m)); threshold=K/(L+p)
            a,b=.75*threshold,1.25*threshold
            f=lambda r:max(H-max(L,K/(2*r)+m*m*r/(2*K)),0.)
            pts=[]
            for E in (L,H):
                q=math.sqrt((E-m)*(E+m));pts.append(K/(E+q))
                if m:pts.append(K*(E+q)/(m*m))
            expected=quad(f,a,b,points=[z for z in pts if a<z<b],epsabs=1e-15)[0]
            got=float(allowed_area(L,H,a,b,x,m))
            self.assertLess(got,(H-L)*(b-a))
            self.assertAlmostEqual(got,expected,places=14)

    def test_normal_geometry_grid(self):
        # Same default q range/mesh and x checkpoints as the original
        # geometry test, without integrating the bath or kinetics.
        q=np.geomspace(1e-7,40.,241)
        rng=np.random.default_rng(53)
        maxerror=0.
        for ratio in (1e-5,.001,.01,.03):
            for x in (.03,.1,1.,5.):
                m=x*ratio; K=(x*x-m*m)/2; e=np.hypot(q,m)
                A=allowed_area(e[:-1,None],e[1:,None],q[:-1][None,:],q[1:][None,:],x,m)
                for i in rng.integers(0,240,35):
                    j0=np.searchsorted(q,K/(e[i]+q[i]))-1
                    for j in (j0-1,j0,j0+1,int(rng.integers(0,240))):
                        if not 0<=j<240:continue
                        a,b=q[j:j+2];L,H=e[i:i+2]
                        f=lambda r:max(H-max(L,K/(2*r)+m*m*r/(2*K)),0.)
                        pts=[]
                        for E in (L,H):
                            p=math.sqrt(max((E-m)*(E+m),0.));pts.extend((K/(E+p),K*(E+p)/(m*m)))
                        expected=quad(f,a,b,points=[z for z in pts if a<z<b],epsabs=1e-18)[0]
                        maxerror=max(maxerror,abs(A[i,j]-expected)/max((b-a)*(H-L),1e-16))
        self.assertLess(maxerror,2e-4)


if __name__=='__main__':
    unittest.main()
