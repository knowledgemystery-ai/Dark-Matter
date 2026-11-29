from unittest import TestCase

import numpy as np

from fd_portal_finite_nonthermal_bath import occupation_at_events


class TestLiveOccupation(TestCase):
    def test_retained_factors_are_not_silently_clipped(self):
        q=np.array([[.0,1.5],[2.,3.]])
        baseline=np.full_like(q,.3)
        pivots=np.array([0.,1.,2.])
        d=np.array([-.1,.0,.2])
        b=occupation_at_events(q,baseline,pivots,d,q.shape)
        np.testing.assert_allclose(b,[[.2,.4],[.5,.5]])
        np.testing.assert_array_equal(baseline,.3)
        with self.assertRaises(ArithmeticError):
            occupation_at_events(q,baseline,pivots,-4*d,q.shape)
