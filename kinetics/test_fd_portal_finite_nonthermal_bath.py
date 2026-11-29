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

    def test_logit_reproduces_knots_and_interpolates_log_odds_shift(self):
        from scipy.special import expit, logit

        knots=np.array([0.,1.,2.])
        reference=expit(-knots)
        wanted=np.array([.37,.18,.095])
        delta=logit(wanted)-logit(reference)
        actual=occupation_at_events(knots,reference,knots,delta,knots.shape,"logit")
        np.testing.assert_allclose(actual,wanted,rtol=3e-15)
        q=np.array([[.5,1.5]])
        midpoint=occupation_at_events(q,expit(-q),knots,delta,q.shape,"logit")
        expected=expit(-q+.5*(delta[:-1]+delta[1:]))
        np.testing.assert_allclose(midpoint,expected,rtol=3e-15)
        np.testing.assert_array_equal(occupation_at_events(q,expit(-q),knots,None,q.shape,"logit"),expit(-q))

    def test_logit_has_no_out_of_range_values_and_rejects_nan_profile(self):
        q=np.array([.5,1.5])
        f=np.array([.6,.1])
        knots=np.array([0.,1.,2.])
        actual=occupation_at_events(q,f,knots,np.array([-20.,0.,20.]),q.shape,"logit")
        self.assertTrue(np.all((actual>0.)&(actual<1.)))
        with self.assertRaises(ArithmeticError):
            occupation_at_events(q,f,knots,np.array([0.,np.nan,0.]),q.shape,"logit")
