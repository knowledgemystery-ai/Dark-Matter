from unittest import TestCase
import numpy as np
from scipy.special import expit
from fd_portal_contact_reference import (ContactPortal,LinearTransferPortal,elastic_rows_contact,
    elastic_rows_linear_transfer,mediator,width)
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons


class TestLinearTransfer(TestCase):
    def test_pair_keeps_kinematics_and_first_order_formula(self):
        T=.0477; orders=(5,9,7)
        base=ContactPortal(orders,75.).geometry(T)
        use=LinearTransferPortal(orders,75.).geometry(T)
        for j in (0,1,2,4):
            np.testing.assert_array_equal(base[j],use[j])
        a=1+2*mediator**2*base[0]**2/(mediator**4+(mediator*width)**2)
        np.testing.assert_allclose(use[3],base[3]*a[:,None],rtol=2e-15)
        self.assertTrue(np.all(use[3]>0.))

    def test_linear_elastic_between_zero_and_exact_and_preserves_balance(self):
        T=.0477
        for m in leptons:
            tests=zip(elastic_rows_contact(T,T,m,7,42.),elastic_rows(T,T,m,7,42.),
                      elastic_rows_linear_transfer(T,T,m,7,42.),strict=True)
            for (Ea,Wa),(Eb,Wb),(Ec,Wc) in tests:
                np.testing.assert_array_equal(Ea,Ec)
                np.testing.assert_array_equal(Eb,Ec)
                self.assertTrue(np.all((0<=Wc)&(Wc<=Wb*(1+3e-14))&(Wb<=Wa*(1+3e-14))))
                f=expit(.4-Ec/T)
                R=Wc*f[:,:,None]*(1-f[:,None,:])
                np.testing.assert_allclose(R,R.swapaxes(-1,-2),rtol=2e-14,atol=1e-300)
