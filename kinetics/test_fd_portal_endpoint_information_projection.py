from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_endpoint_information_projection import entropy, fit, relative_entropy


class TestInformationFit(TestCase):
    def test_same_two_numbers_do_not_fix_a_tail(self):
        k=np.array([.01,.033,.058,.12,.25])
        v=np.array([.4,.8,.9,1.,2.])
        f=expit(-.7-k/.041)
        n=np.cross(np.ones(3),k[1:4])
        g=f.copy()
        g[1:4]+=.12*n/v[1:4]
        y, receipt=fit(v,k,g)
        np.testing.assert_allclose(y,f,rtol=2e-13,atol=0.)
        np.testing.assert_allclose([v@y,v@(y*k)],[v@g,v@(g*k)],rtol=2e-13,atol=0.)
        self.assertGreater(receipt["fd_relative_entropy"],0.)
        self.assertAlmostEqual(float(v@(entropy(y)-entropy(g))),receipt["fd_relative_entropy"],places=14)
        self.assertGreater(abs(y[3]-g[3]),.001)

    def test_exact_fd_and_machine_scale_kl(self):
        k=np.geomspace(.01,.62,15)
        v=k*k
        f=expit(.1-k/.035)
        g,receipt=fit(v,k,f)
        np.testing.assert_allclose(g,f,rtol=3e-13,atol=0.)
        self.assertLess(receipt["fd_relative_entropy"],1e-26)
        x=np.array([.01,.10,.8])
        y=x+1e-9
        np.testing.assert_allclose(relative_entropy(x,y),((x-y)**2)/(2*y*(1-y)),rtol=1e-7,atol=0.)
