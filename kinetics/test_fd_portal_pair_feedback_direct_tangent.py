from unittest import TestCase

import numpy as np

from fd_portal_pair_feedback_direct_tangent import response


class TestDirectPauliTangent(TestCase):
    def test_original_momenta_analytic_derivative(self):
        fa=np.array([.15,.4,.02,.005])
        fb=np.array([.05,.34,.14,.4])
        ga=np.array([.02,-.01,.004,.003])
        gb=np.array([.005,.001,-.01,.027])
        up=np.array([1.,2.,.3,.2])
        inv=np.array([2.,.2,.1,.06])
        def signed(a,b):
            return np.array([up*(1-a)*(1-b),-inv*a*b])
        h=.5
        direct=(signed(fa+h*ga,fb+h*gb)-signed(fa-h*ga,fb-h*gb))/(2*h)
        np.testing.assert_allclose(response(up,inv,fa,fb,ga,gb),direct,atol=3e-16,rtol=1e-14)
        np.testing.assert_allclose(response(up,inv,fb,fa,gb,ga),direct,atol=3e-16,rtol=1e-14)
        np.testing.assert_array_equal(response(up,inv,fa,fb,0.,0.),0.)
