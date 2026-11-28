from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from fd_portal_entropy_held_cap_envelope import bracket
from fd_portal_entropy_minimum_cap_for_margin import invert


def get(stem):
    return json.loads((Path(__file__).parent/'results'/f'fd-portal-entropy-{stem}-2026-11-28.json').read_bytes())


class InverseMargin(unittest.TestCase):
    def test_exact_witness_and_cross_margin(self):
        a=get('minimum-cap-for-margin')
        z=get('held-cap-envelope')
        M=get('minimum-slew-matrices')['rows']
        d=list(map(F,a['strict_shared_control']))
        t=F(a['required_margin'])
        lo,hi=map(F,a['bound_exact'])
        U=[F(float(o)) for o in M[0]['exact_binary_widths']]
        slew=max(2*sum(U)*abs(x-y)/(u+v) for x,y,u,v in zip(d[:-1],d[1:],U[:-1],U[1:],strict=True))
        self.assertEqual(slew,hi)
        self.assertTrue(F(13)<lo<=hi<F(14))
        self.assertLess(hi-lo,F('0.000019'))
        self.assertEqual(sum(u*x for u,x in zip(U,d,strict=True)),F(a['exact_witness_area']))
        self.assertEqual(bracket(z,lo)[1],t)
        self.assertLess(bracket(z,lo-F('0.001'))[1],t)
        for form,g in zip(M,a['strict_negative_determinants'],strict=True):
            A=form['normalized_reference_form']
            B=form['normalized_interval_excess_forms']
            x,y,z0,h=[F(float(A[i][j]))+sum(F(float(u[i][j]))*(1-v) for u,v in zip(B,d,strict=True))+
                       (t if i==j else 0) for i,j in ((0,0),(0,1),(1,0),(1,1))]
            self.assertLess(max(x,h),0)
            self.assertEqual(x*h-((y+z0)/2)**2,F(g))
        with self.assertRaisesRegex(ValueError,'not strictly bracketed'):
            invert(z,[form['normalized_reference_form'] for form in M],
                   [form['normalized_interval_excess_forms'] for form in M],M[0]['exact_binary_widths'],F('0.001'))


if __name__=='__main__':
    unittest.main()
