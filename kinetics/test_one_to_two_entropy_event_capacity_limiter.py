import unittest
from types import SimpleNamespace
import numpy as np

from one_to_two_entropy_event_capacity_limiter import Stage


def stub(rate):
    a=np.ones(1)
    return SimpleNamespace(nq=2,ip=np.zeros(1,dtype=int),ic=np.zeros(1,dtype=int),
                           wp=.5*a,wc=.5*a,parentE=2*a,phi_volume=np.ones(2),chi_volume=np.ones(2),
                           event=lambda y:(rate*a,abs(rate)*a,np.zeros(1,dtype=bool)))


class CapacityLimiter(unittest.TestCase):
    def test_positive_event_limited_by_full_fermion_bin(self):
        s=Stage(stub(1.))
        a=np.array([0.,0.,.9,.3])
        y,en,g,removed=s.step(a,1.)
        np.testing.assert_allclose(y,[.1,.1,1.,.4])
        self.assertAlmostEqual(en,.4)
        self.assertAlmostEqual(g,2.)
        self.assertAlmostEqual(removed,1.6)
        self.assertLessEqual(y[2],1.)

    def test_inverse_event_bounded_by_both_receivers(self):
        s=Stage(stub(-1.))
        a=np.array([.05,.2,.1,.3])
        y,en,g,removed=s.step(a,1.)
        np.testing.assert_allclose(y,[0.,.15,.05,.25],atol=1e-14)
        self.assertAlmostEqual(en,-.2)
        self.assertAlmostEqual(removed,1.8)
        self.assertGreaterEqual(y.min(),0)
