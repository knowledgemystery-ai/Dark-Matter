from unittest import TestCase
import numpy as np
from scipy.special import expit
from fd_portal_contact_reference import ContactMatchedMassPortal,elastic_rows_mass_scaled,mediator
from positive_fd_portal_quadrature_reference import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons


class TestMatchedMass(TestCase):
    def test_subpole_timelike_order_with_equal_zero_transfer(self):
        t=(5,9,8); T=.0477
        baseline=PositivePortal(t,75.).geometry(T)
        a=ContactMatchedMassPortal(t,75.,.95).geometry(T)
        b=ContactMatchedMassPortal(t,75.,1.05).geometry(T)
        for i in (0,1,2,4):
            np.testing.assert_array_equal(a[i],baseline[i])
            np.testing.assert_array_equal(b[i],baseline[i])
        good=baseline[0]<.95*mediator
        self.assertTrue(np.any(good))
        self.assertTrue(np.all(a[3][good]>=baseline[3][good]*(1-1e-14)))
        self.assertTrue(np.all(b[3][good]<=baseline[3][good]*(1+1e-14)))

    def test_spacelike_order_and_thermal_balance(self):
        T=.0477
        for m in leptons:
            tapes=zip(elastic_rows_mass_scaled(T,T,m,6,42.,.95),elastic_rows(T,T,m,6,42.),
                      elastic_rows_mass_scaled(T,T,m,6,42.,1.05),strict=True)
            for (e,a),(q,b),(z,v) in tapes:
                np.testing.assert_array_equal(e,q)
                np.testing.assert_array_equal(q,z)
                self.assertTrue(np.all(a<=b*(1+1e-14)))
                self.assertTrue(np.all(v>=b*(1-1e-14)))
                g=expit(.23-z/T)
                W=v*g[:,:,None]*(1-g[:,None,:])
                np.testing.assert_allclose(W,W.swapaxes(-1,-2),rtol=2e-14,atol=1e-300)
