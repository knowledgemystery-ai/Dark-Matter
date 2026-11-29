from unittest import TestCase

import numpy as np

from fd_portal_pair_elastic_mixed_tangent import elastic_response, redistrib


class TestMixedTangent(TestCase):
    def test_directional_central_derivative_and_count(self):
        f=np.array([[.11,.32,.48],[.62,.3,.01]])
        g=np.array([[.012,-.017,.002],[-.01,.004,.021]])
        W=np.arange(1,19).reshape(2,3,3)/24.
        def rate(u):
            return W*u[:,:,None]*(1-u[:,None,:])
        h=.4
        d=elastic_response(f,g,W)
        np.testing.assert_allclose(d,(rate(f+h*g)-rate(f-h*g))/(2*h),rtol=2e-14,atol=1e-16)
        np.testing.assert_allclose(redistrib(d).sum(axis=-1), 0., atol=3e-18)
        K=np.array([[.2,.24,.4],[.09,.22,.38]])
        direct=(d*(K[:,None,:]-K[:,:,None])).sum()
        np.testing.assert_allclose(np.sum(redistrib(d)*K),direct,rtol=3e-15)

    def test_elastic_antisymmetry_zero_for_equal_momenta(self):
        e=np.array([1.,1.,1.])
        m=np.array([[1.,2.,.3],[.4,3.,.2],[.7,.8,1.]])
        self.assertAlmostEqual(float(redistrib(m)@e),0.,places=14)
