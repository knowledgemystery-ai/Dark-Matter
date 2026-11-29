from unittest import TestCase
import numpy as np
from scipy.special import expit
from fd_portal_contact_reference import ContactPortal,elastic_rows_contact,mediator,width
from positive_fd_portal_quadrature_reference import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons


class TestContactControl(TestCase):
    def test_pair_kinematics_identical_and_bw_removed(self):
        T=.0477
        t=(5,9,7)
        a=PositivePortal(t,75.).geometry(T)
        b=ContactPortal(t,75.).geometry(T)
        for j in (0,1,2,4):
            np.testing.assert_array_equal(a[j],b[j])
        v=((a[0]**2-mediator**2)**2+(mediator*width)**2)/(mediator**4+(mediator*width)**2)
        np.testing.assert_allclose(b[3],a[3]*v[:,None],rtol=2e-15)
        self.assertTrue(np.all(b[3]>0.))

    def test_elastic_zero_transfer_control_preserves_reciprocity(self):
        T=.0477
        for m in leptons:
            for (E,W),(F,V) in zip(elastic_rows(T,T,m,7,42.),elastic_rows_contact(T,T,m,7,42.),strict=True):
                np.testing.assert_array_equal(E,F)
                self.assertTrue(np.all(V>=W*(1-2e-14)))
                h=expit(.4-E/T)
                Q=V*h[:,:,None]*(1-h[:,None,:])
                np.testing.assert_allclose(Q,Q.swapaxes(-1,-2),rtol=2e-14,atol=1e-300)
