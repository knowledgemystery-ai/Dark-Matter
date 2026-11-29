from unittest import TestCase
import numpy as np
from fd_portal_pair_projection_probe import event_arrays
from positive_fd_portal_quadrature_reference import PositivePortal


class TestPairSpinControl(TestCase):
    def test_unblocked_angle_sum_and_event_balance_are_unchanged(self):
        T=.0477
        p=PositivePortal((7,9,12),75.)
        a=event_arrays(p,T,T)
        b=event_arrays(p,T,T,spin_l2=False)
        np.testing.assert_array_equal(a[0],b[0])
        np.testing.assert_array_equal(a[1],b[1])
        for u,v in zip(a[2:],b[2:],strict=True):
            self.assertGreater(np.max(np.abs(u-v)),0.)
            np.testing.assert_allclose(u.reshape(-1,12).sum(axis=1),v.reshape(-1,12).sum(axis=1),
                                       rtol=3e-14,atol=1e-290)
        for u,v,F,R in (a,b):
            ok=(F>1e-270)&(R>1e-270)
            self.assertTrue(np.any(ok))
            np.testing.assert_allclose(np.log(F[ok])-np.log(R[ok])+(u[ok]+v[ok])/T,0.,
                                       rtol=0,atol=5e-13)
