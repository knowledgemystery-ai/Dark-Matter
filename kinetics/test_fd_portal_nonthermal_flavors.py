from unittest import TestCase

import numpy as np

from fd_portal_pair_projection_probe import event_arrays
from positive_fd_portal_quadrature_reference import PositivePortal,leptons


class TestNonthermalFlavorMeasures(TestCase):
    def test_separated_directed_weights_sum_to_original_positive_measure(self):
        portal=PositivePortal((5,8,6),tail=35.)
        u,v,f,r,parts=event_arrays(portal,.0477,.0283,by_flavor=True)
        old=event_arrays(portal,.0477,.0283)
        for actual,previous in zip((u,v,f,r),old,strict=True):
            np.testing.assert_array_equal(actual,previous)
        self.assertEqual(parts.shape,(len(leptons),2,len(u)))
        self.assertTrue(np.all(parts>=0))
        np.testing.assert_array_equal(parts.sum(axis=0),np.stack((f,r)))
        for flavor in parts:
            self.assertGreater(flavor[0].sum(),0.)
