"""Independent rational primal and dual verification of the finite envelope."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import unittest

from fd_portal_entropy_held_cap_envelope import bracket, pieces


def load(name):
    return (Path(__file__).parent/'results'/f'fd-portal-entropy-{name}-2026-11-28.json').read_bytes()


def verify_primal(H,R,w,area,x,r,cap):
    assert len(x)==len(w)==8
    assert min(x)>=0 and max(x)<=1 and 0<r<1
    assert sum(a*b for a,b in zip(w,x,strict=True))<=area
    assert all(abs(a-b)*2*sum(w)<=cap*(c+d) for a,b,c,d in zip(x[:-1],x[1:],w[:-1],w[1:],strict=True))
    for A,B in zip(H,R,strict=True):
        a,b,c,d=[A[i][j]+sum((1-u)*E[i][j] for u,E in zip(x,B,strict=True))
                 +(r if i==j else 0) for i,j in ((0,0),(0,1),(1,0),(1,1))]
        assert a<0 and d<0 and a*d-(b+c)**2/4>0


def check_dual(H,R,w,area,row):
    cap=F(row['cap'])
    dlim=area/sum(w)
    c=[u/sum(w) for u in w]
    t=[(a+b)/(2*sum(w)) for a,b in zip(w[:-1],w[1:],strict=True)]
    g=list(map(F,row['dual_direction_weights']))
    v=list(map(F,row['dual_slew_weights']))
    a=F(row['dual_area_weight'])
    assert len(v)==14 and min(g+v+[a])>=0
    r=F(0)
    k=[-a*u for u in c]
    ell=-a*dlim
    for (setting,uv),zz in zip(row['dual_directions'],g,strict=True):
        u0,u1=map(F,uv)
        z0,z1,z2=u0*u0,u0*u1,u1*u1
        def quadratic(M):
            return z0*M[0][0]+z1*(M[0][1]+M[1][0])+z2*M[1][1]
        x=[quadratic(M) for M in R[setting]]
        ell+=zz*(quadratic(H[setting])+sum(x))
        r+=zz*(z0+z2)
        k=[Ki+zz*gi for Ki,gi in zip(k,x,strict=True)]
    for i in range(7):
        z=v[i]-v[i+7]
        k[i]+=z
        k[i+1]-=z
    s=sum((a+b)*z for a,b,z in zip(v[:7],v[7:],t,strict=True))
    assert s>=0
    intercept=sum(max(u,0) for u in k)+max(1-r,0)-ell
    assert F(row['upper_slope'])==s
    assert F(row['upper'])==s*cap+intercept
    return s,intercept


class HeldEnvelope(unittest.TestCase):
    def test_maximum_can_be_between_knots(self):
        grid=[dict(cap=F(0),lower=F(0),upper=F(1),upper_slope=F(1)),
              dict(cap=F(2),lower=F(0),upper=F(1),upper_slope=F(-1))]
        _,d=pieces(grid)
        self.assertEqual((d[0]['max_gap'],d[0]['cap_at_max']),(F(2),F(1)))

    def test_archive_with_rational_oracle(self):
        x=json.loads(load('held-cap-envelope'))
        p=load('minimum-slew-matrices')
        self.assertEqual(sha256(p).hexdigest(),x['primary_archive_sha256'])
        a=json.loads(p)['rows']
        q=lambda A:[[F(float(z)) for z in r] for r in A]
        H=[q(b['normalized_reference_form']) for b in a]
        R=[[q(A) for A in b['normalized_interval_excess_forms']] for b in a]
        w=[F(float(t)) for t in a[0]['exact_binary_widths']]
        c=F(x['exact_clock_ceiling'])
        self.assertEqual(c,min(F(float(z['unrestricted_area_interval'][1]))*F(10001,10000) for z in a))
        K=x['exact_knots']
        V=[F(k['cap']) for k in K]
        L=[]
        for k in K:
            d=list(map(F,k['anchor']))
            verify_primal(H,R,w,c,d,F(k['lower']),F(k['cap']))
            L.append(check_dual(H,R,w,c,k))
        self.assertEqual(L,[tuple(map(F,l)) for l in x['affine_exact_upper_lines']])
        # Independent enumeration: build each straight dual's validity
        # intervals, by comparing against every other line. Test the interval
        # corners where that line is active, including exact ties.
        global_gap=F(0)
        for j,(v0,v1) in enumerate(zip(V[:-1],V[1:],strict=True)):
            intervals=[]
            for s,b in L:
                lo,hi=v0,v1
                for t,c0 in L:
                    if s>t: hi=min(hi,(c0-b)/(s-t))
                    elif s<t: lo=max(lo,(c0-b)/(s-t))
                    elif b>c0: hi=lo-1
                if lo<=hi:
                    intervals.extend([lo,hi])
            self.assertTrue(intervals)
            for z in intervals:
                y=(z-v0)/(v1-v0)
                lo=(1-y)*F(K[j]['lower'])+y*F(K[j+1]['lower'])
                hi=min(s*z+b for s,b in L)
                global_gap=max(global_gap,hi-lo)
        self.assertEqual(global_gap,F(x['exact_max_gap']))
        self.assertLess(global_gap,F('5.2e-12'))
        for cap in map(F,['11.21','11.25','12','13.5','14','15.7','16']):
            lo,hi=bracket(x,cap)
            self.assertTrue(0<lo<=hi and hi-lo<=global_gap)
        with self.assertRaisesRegex(ValueError,'outside'):
            bracket(x,'16.01')


if __name__=='__main__':
    unittest.main()
