from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_balanced_pair_incidence import entropy,parts,remap
from fd_portal_pair_incidence import compress


class TestPairBalance(TestCase):
    def test_common_t_chemical_fixed_point_and_entropy(self):
        T=.09
        p=np.array([.10,.16,.24,.39,.50])
        a=np.array([.13,.17,.39,.40,.27])
        b=np.array([.18,.49,.42,.43,.47])
        mob=np.array([1.,.8,.46,.65,.92])
        ex=np.exp((a+b)/(2*T))
        F,R=remap(p,a,b,mob/ex,mob*ex,T)
        self.assertTrue(np.all(F>=0.) and np.all(R>=0.))
        self.assertTrue(np.array_equal(F,F.T) and np.array_equal(R,R.T))
        eq=expit(-p/T)
        val=parts(F,R,eq)
        np.testing.assert_allclose(val[0],val[1],rtol=5e-15,atol=1e-17)
        for eta in (-.3,.3):
            d=parts(F,R,expit(eta-p/T))
            np.testing.assert_allclose((d[0]-d[1]).sum()/d.sum(),-np.tanh(eta),rtol=8e-15)
        D,C=compress(p,a,b,mob/ex,mob*ex)[:2]
        g=parts(D,C,eq)
        raw=g[0]-g[1]
        self.assertGreater(float(abs(raw).sum()),1e-5)
        tilt=expit(-p/T+1e-6*raw/max(abs(raw)))
        z,w,q=entropy(F,R,tilt,p,T)
        self.assertGreater(w,0.)
        self.assertGreaterEqual(q,0.)
        np.testing.assert_allclose(z,w,rtol=2e-7,atol=1e-17)
        self.assertLess(entropy(D,C,tilt,p,T)[1],0.)
