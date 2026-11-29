from unittest import TestCase
import numpy as np
from scipy.special import expit
from fd_portal_contact_reference import (ContactPortal,QuadraticTransferPortal,
    elastic_rows_quadratic_transfer,mediator,width)
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons


class TestQuadraticTransfer(TestCase):
    def test_timelike_second_order_polynomial(self):
        T=.0477
        t=(7,9,10)
        a=ContactPortal(t,75.).geometry(T)
        b=QuadraticTransferPortal(t,75.).geometry(T)
        for i in (0,1,2,4):
            np.testing.assert_array_equal(a[i],b[i])
        D=mediator**4+(mediator*width)**2
        x=a[0]**2
        P=1+2*mediator**2*x/D+(4*mediator**4/D**2-1/D)*x*x
        np.testing.assert_allclose(a[3]*P[:,None],b[3],rtol=2e-15)

    def test_quadratic_spacelike_weights_and_reciprocity(self):
        for m in leptons:
            T=.0477
            for (E,W),(F,V) in zip(elastic_rows(T,T,m,7,42.),elastic_rows_quadratic_transfer(T,T,m,7,42.),strict=True):
                np.testing.assert_array_equal(E,F)
                self.assertTrue(np.all(V>=W*(1-3e-14)))
                g=expit(.41-F/T)
                P=V*g[:,:,None]*(1-g[:,None,:])
                np.testing.assert_allclose(P,P.swapaxes(-1,-2),rtol=2e-14,atol=1e-300)
