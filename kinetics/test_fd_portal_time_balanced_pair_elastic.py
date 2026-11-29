from unittest import TestCase

import numpy as np

from fd_portal_balanced_elastic_incidence import elastic_rhs
from fd_portal_time_balanced_pair_elastic import elastic_polynomial


class TestCombined(TestCase):
    def test_elastic_batched_quadratic_and_exact_number(self):
        G=np.array([[.5,.73,.21],[.15,.13,.51],[.19,.86,.22]])
        V=np.array([.6,1.4,2.5])
        f=np.array([.4,.19,.054])
        d=np.array([[.002,-.05,.011],[-.06,.071,-.012]])
        a,b,c=elastic_polynomial(G,f,V,d)
        np.testing.assert_allclose(a*V,elastic_rhs(G,f),rtol=1e-14)
        for i,w in enumerate(d):
            np.testing.assert_allclose((a+b[i]+c[i])*V,elastic_rhs(G,f+w),rtol=1e-14,atol=1e-16)
            self.assertAlmostEqual(float((a+b[i]+c[i])@V),0.,places=14)
