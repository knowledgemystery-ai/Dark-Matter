"""Independent rational checks of the archived finite area certificates."""
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import unittest

import numpy as np

from fd_portal_entropy_minimum_area_for_margin import solve


def path(name):
    return (Path(__file__).parent/'results'/f'fd-portal-entropy-{name}-2026-11-28.json')


class AreaCertificate(unittest.TestCase):
    def test_single_active_interval_against_exact_analytic_cost(self):
        H=[-np.eye(2)]*2
        R=np.zeros((2,8,2,2))
        R[:,0]=2*np.eye(2)
        w=[1e-5]*8
        r=solve(H,R,w,F(12),F('0.01'))
        a,b=r['exact_area_bounds']
        value=F(w[0])*F(101,200)
        self.assertLessEqual(a,value)
        self.assertGreater(b,value)

    def test_full_exact_primal_dual_and_cross_cost(self):
        x=json.loads(path('minimum-area-for-margin').read_bytes())
        buf=path('minimum-slew-matrices').read_bytes()
        self.assertEqual(sha256(buf).hexdigest(),x['matrix_sha256'])
        z=json.loads(buf)['rows']
        q=lambda M:[[F(float(x)) for x in row] for row in M]
        H=[q(b['normalized_reference_form']) for b in z]
        R=[[q(E) for E in b['normalized_interval_excess_forms']] for b in z]
        w=[F(float(v)) for v in z[0]['exact_binary_widths']]
        W=sum(w)
        T=[(a+b)/(2*W) for a,b in zip(w[:-1],w[1:],strict=True)]
        target=F(x['target_margin'])
        A=F(x['exact_previous_common_clock_ceiling'])
        older=F(1)
        for row in x['rows']:
            cap=F(row['cap'])
            d=list(map(F,row['strict_shared_vector']))
            lo,hi=map(F,row['exact_area_bounds'])
            self.assertEqual(hi,sum(a*b for a,b in zip(d,w,strict=True)))
            self.assertLess(hi,older)
            older=lo
            self.assertTrue(0<hi-lo<F('5e-13'))
            self.assertTrue(all(0<=v<=1 for v in d))
            self.assertTrue(all(abs(a-b)<=cap*c for a,b,c in zip(d[:-1],d[1:],T,strict=True)))
            for H0,R0,det in zip(H,R,row['determinants'],strict=True):
                a,b,c,e=(H0[i][j]+sum((1-zz)*M[i][j] for zz,M in zip(d,R0,strict=True))
                         +(target if i==j else 0) for i,j in ((0,0),(0,1),(1,0),(1,1)))
                self.assertLess(max(a,e),0)
                self.assertEqual(a*e-(b+c)**2/4,F(det))
            mu=list(map(F,row['adjacent_multipliers']))
            lam=list(map(F,row['directional_multipliers']))
            self.assertTrue(all(t>=0 for t in mu+lam))
            rhs=-cap*sum(t*(a+b) for t,a,b in zip(T,mu[:7],mu[7:],strict=True))
            g=[F(0)]*8
            for ((i,qv),lam0) in zip(row['directional_constraints'],lam,strict=True):
                p0,p1=map(F,qv)
                def quad(M):
                    return p0*p0*M[0][0]+p0*p1*(M[0][1]+M[1][0])+p1*p1*M[1][1]
                parts=list(map(quad,R[i]))
                rhs+=lam0*(quad(H[i])+sum(parts)+target*(p0*p0+p1*p1))
                g=[a+lam0*b for a,b in zip(g,parts,strict=True)]
            for j,(l,h) in enumerate(zip(mu[:7],mu[7:],strict=True)):
                g[j]+=l-h
                g[j+1]-=l-h
            self.assertEqual(lo,W*rhs+sum(min(a-W*b,0) for a,b in zip(w,g,strict=True)))
            self.assertTrue(lo>A if cap==12 else hi<A)


if __name__=='__main__':
    unittest.main()
