from unittest import TestCase

import numpy as np

from fd_portal_fixed_chart_pair_feedback import directed, value
from fd_portal_pair_feedback_attribution import split


class TestAttribution(TestCase):
    def test_independent_directional_quadratic_difference(self):
        M=np.array([[[.8,.7,.6],[.7,.5,.4],[.6,.4,.3]],
                    [[.21,.14,.19],[.14,.31,.09],[.19,.09,.17]]])
        f=np.array([.44,.31,.09])
        vol=np.array([.8,1.4,3.1])
        d=np.array([.013,-.018,.023])
        a=split(M,f,vol,d)
        h=.4
        # The central difference of this quadratic function is its derivative.
        d0=(directed(M,f+h*d)-directed(M,f-h*d))/(2*h)/vol
        d0[1]*=-1
        np.testing.assert_allclose(a.sum(axis=1),d0,rtol=2e-13,atol=2e-16)
        np.testing.assert_allclose(a.sum(axis=(0,1)),value(M,f,vol,d)[1][0],rtol=2e-14)
        count=a @ vol
        np.testing.assert_allclose(count[:,0],count[:,1],rtol=2e-14)
        kin=a @ (vol*np.array([.05,.09,.19]))
        self.assertTrue(np.all(abs(kin[:,0]-kin[:,1])>1e-6))
