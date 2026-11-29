from unittest import TestCase

import numpy as np

from fd_portal_coherent_second_order import feedback_terms


class TestCoherent(TestCase):
    def test_independent_displaced_rate_and_count_channels(self):
        z=np.array([[1.,3.,.1],[0.,.3,-.05]])
        p=np.array([[-1.,.5,.02],[0.,2.,.1]])
        t=np.array([[.2,.6,.3],[0.,-.2,.4]])
        h=.07; e=1e-4
        q=feedback_terms(z,p,t,h)
        exact=((z+e*(p+t))/(1+e*h)-(z-e*(p+t))/(1-e*h))/(2*e)
        np.testing.assert_allclose(q[-1],exact,rtol=1e-9)
        np.testing.assert_array_equal(q[:,1,0],0.)
        np.testing.assert_allclose(q[:-1].sum(axis=0),q[-1],rtol=1e-15)
