from unittest import TestCase

import numpy as np

from fd_portal_pair_projection_windows import kinetic, moments


class TestPairWindows(TestCase):
    def test_both_daughters_and_directions_counted(self):
        a = np.array([[1.,0],[.25,.75],[0,1.]])
        b = np.array([[0,1],[.7,.3],[1.,0]])
        k1, k2 = np.array([2.,2.,2.]), np.array([3.,1.,2.])
        weights = np.array([[1.,2,3],[0.,1,0]])
        x = moments(a,b,k1,k2,weights)
        np.testing.assert_allclose(x[:, :, 0].sum(axis=1), 2*weights.sum(axis=1))
        np.testing.assert_allclose(x[:, :, 1].sum(axis=1), weights @ (k1+k2))
        np.testing.assert_allclose(x[1, :, 0], [.95,1.05])
        np.testing.assert_allclose(x[1, :, 1], [1.2,1.8])

    def test_redshifted_kinetic_keeps_positive_tiny_sign(self):
        self.assertEqual(float(kinetic(0.)),0.)
        p = np.array([1e-15,1e-12,1e-9])
        self.assertTrue(np.all(kinetic(p)>0.))
        np.testing.assert_allclose(kinetic(p)/kinetic(p/2), 4., rtol=5e-15)
