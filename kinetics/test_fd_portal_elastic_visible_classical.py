from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_pair_elastic_mixed_tangent import elastic_rows, leptons, redistrib


class TestClassicalVisibleElastic(TestCase):
    def test_exact_kinematics_and_detailed_balance(self):
        T,D=.043,.031
        for m in leptons[:2]:
            base=elastic_rows(T,D,m,12,42.)
            alt=elastic_rows(T,D,m,12,42.,visible_classical=True)
            for (E,W),(e,w) in zip(base,alt,strict=True):
                np.testing.assert_array_equal(E,e)
                self.assertTrue(np.all(w>=W*(1.-3e-14)))
                self.assertTrue(np.all(w<=4.*W*(1.+3e-14)))
                ratio=np.exp((e[:,:,None]-e[:,None,:])/T)
                np.testing.assert_allclose(w,w.swapaxes(1,2)*ratio,rtol=8e-14,atol=1e-280)
                fd=expit(.24-e/T)
                R=w*fd[:,:,None]*(1.-fd[:,None,:])
                np.testing.assert_allclose(R,R.swapaxes(1,2),rtol=8e-14,atol=1e-280)
                z=redistrib(w*expit(-e/(T*1.2))[:,:,None]*(1-expit(-e/(T*1.2)))[:,None,:])
                self.assertLess(abs(z.sum()),1e-13*w.sum())
