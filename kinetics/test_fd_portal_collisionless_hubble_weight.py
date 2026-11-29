from unittest import TestCase

import numpy as np

from fd_portal_collisionless_hubble_weight import free_background


class TestFreeBackground(TestCase):
    def test_number_pressure_and_radiation_scaling(self):
        h=2e-5
        x=.72
        a=np.asarray(free_background(x,.029,.4,168,85.))
        b=np.asarray(free_background(0.,.029,.4,168,85.))
        np.testing.assert_allclose(a[0],b[0]*np.exp(-3*x),rtol=1e-14)
        np.testing.assert_allclose(a[4],b[4]*np.exp(-4*x),rtol=1e-14)
        left=free_background(x-h,.029,.4,168,85.)[1]
        right=free_background(x+h,.029,.4,168,85.)[1]
        self.assertLess(abs((right-left)/(2*h)/(-3*(a[1]+a[2]))-1),2e-9)
        self.assertGreater(a[3],0.)
        self.assertLess(a[2],a[1]/3)
