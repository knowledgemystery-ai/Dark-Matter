from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_balanced_pair_incidence import parts
from fd_portal_two_balance_pair_elastic import pair_at_interpolated_time


class TestTwoBalance(TestCase):
    def test_pair_balance_at_actual_intermediate_temp(self):
        E=np.array([.13,.23,.29])
        p=E*.92; b=E*1.2
        X=np.exp((p[:,None]+p[None,:])/(2*.09))
        Y=np.exp((b[:,None]+b[None,:])/(2*.15))
        A=np.array([[.3,.09,0],[.09,.4,.2],[0,.2,.7]])
        B=np.array([[.6,0,.1],[0,.3,.5],[.1,.5,.2]])
        F,R=pair_at_interpolated_time(np.stack((A/X,A*X)),np.stack((B/Y,B*Y)),.4,E,.12)
        self.assertTrue(np.all(F>=0) and np.all(R>=0))
        self.assertTrue(np.array_equal(F,F.T) and np.array_equal(R,R.T))
        g=parts(F,R,expit(-E/.12))
        np.testing.assert_allclose(g[0],g[1],rtol=4e-15,atol=1e-17)
        for e in (-.2,.2):
            t=parts(F,R,expit(e-E/.12))
            np.testing.assert_allclose(np.sum(t[0]-t[1])/t.sum(),-np.tanh(e),rtol=6e-15)

    def test_geometric_mean_and_positive_sum_do_not_commute(self):
        a=np.array([.01,.1,.75]); b=np.array([.4,.2,.3])
        w=np.array([.42,.51,.07])
        before=w@(np.sqrt(a)*np.sqrt(b))
        after=np.sqrt((w@a)*(w@b))
        self.assertLess(before,after)
