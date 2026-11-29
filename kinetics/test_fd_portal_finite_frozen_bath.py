from unittest import TestCase

import numpy as np

from fd_portal_finite_frozen_bath import recover_visible_temperature


class Radiation:
    def state(self,T):
        return 3*T**4, T**4, 4*T**3, 12*T**3


class TestEntropyInverse(TestCase):
    def test_known_finite_radiation_entropy_relation(self):
        T=.025
        for r in (-.02,0.,.02):
            eps=4*T**3*r
            t=recover_visible_temperature(Radiation(),T,eps)
            np.testing.assert_allclose(t,T*(1+r)**(1/3),rtol=1e-13)
        tiny=-1e-7
        t=recover_visible_temperature(Radiation(),T,4*T**3*tiny)
        self.assertLess(abs((t/T-1)/(tiny/3)-1),1e-6)
