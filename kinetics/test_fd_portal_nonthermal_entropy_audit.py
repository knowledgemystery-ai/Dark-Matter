from unittest import TestCase

import numpy as np

from fd_portal_nonthermal_entropy_audit import elastic_event_entropy,pair_event_entropy


class TestEntropyLedgers(TestCase):
    def test_pair_sign_and_elastic_antisymmetric_form(self):
        a=np.array([-.2,.7,1.4])
        b=np.array([.1,-.3,-.8])
        R=np.array([1.,2.,3.])
        P=R*np.exp(-(a+b))
        q=pair_event_entropy(P-R,a,b)
        np.testing.assert_allclose(q,(P-R)*np.log(P/R),rtol=3e-15)
        self.assertGreaterEqual(q.min(),0.)
        z=np.array([.3,-.2,1.])
        W=np.ones((3,3))*np.exp((z[:,None]-z[None,:])/2)
        entropy=elastic_event_entropy(W,z)
        self.assertGreaterEqual(entropy.min(),0.)
        np.testing.assert_allclose(entropy.sum(),-(W.sum(axis=0)-W.sum(axis=1))@z)
