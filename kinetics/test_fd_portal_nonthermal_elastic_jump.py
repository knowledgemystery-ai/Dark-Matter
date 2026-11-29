import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from fd_portal_nonthermal_elastic_jump import weights


class TestElasticJump(TestCase):
    def test_analytic_derivatives_against_independent_stencil(self):
        q=np.array([.05,1.,8.,16.,32.,48.,64.])
        eps=.0001*(1+q)
        momentum_scale=.004
        Y,d,d2=weights(q,momentum_scale)
        S=lambda r:weights(r,momentum_scale)[0]
        x1,x2,y1,y2=S(q-eps),S(q-2*eps),S(q+eps),S(q+2*eps)
        fd=(-y2+8*y1-8*x1+x2)/(12*eps[:,None])
        fd2=(-y2+16*y1-30*Y+16*x1-x2)/(12*eps[:,None]**2)
        np.testing.assert_allclose(fd,d,atol=4e-13,rtol=1e-9)
        np.testing.assert_allclose(fd2,d2,atol=3e-11,rtol=6e-6)

    def test_no_double_counting_and_hybrid_error_bound(self):
        p=Path(__file__).parent/'results'/'fd-portal-nonthermal-elastic-jump-2026-11-29.json'
        cases=json.loads(p.read_bytes())['cases']
        for out in cases.values():
            A=np.asarray(out['hybrid_abs_error_over_abs_activity'])
            M=np.asarray(out['moments'])
            self.assertTrue(np.all(np.diff(A,axis=0)>=0))
            signed=np.asarray(out['hybrid_signed_error_over_signed'])*M[0]/M[1]
            self.assertTrue(np.all(np.abs(signed)<=A*(1+1e-12)))
            self.assertAlmostEqual(out['coordinate_taylor_error_over_signed'][1][0],0.,places=13)
