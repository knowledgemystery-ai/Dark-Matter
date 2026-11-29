"""Independent synthetic projection adversaries and mesh convergence."""
from unittest import TestCase

import numpy as np

from fd_portal_pair_projection_core import (
    convex_step_coefficients, deposit, factorized_parent_defect,
)


def verify_boundary_ledgers_and_no_go():
    pivots = np.array([.12, .126, .142, .19, .21, .37])
    ea = np.array([.125, .13, .26, .4, .12, .19])
    eb = np.array([.21, .142, .325, .19, .33, .37])
    raw = np.array([1., 2., 3., 4., 1.2, .8])
    keep = np.array([True, True, True, False, True, True])
    f = np.array([.7, 0., .4, 1., .1, .3])
    direction = deposit(f, pivots, ea, eb, raw, 2*raw)
    forward, reverse, physical, untracked, original, bound = direction
    assert reverse[1] == 0. and forward[3] == 0.
    assert forward[1] > 0. and reverse[3] > 0.
    assert np.allclose([forward@pivots, reverse@pivots], physical, rtol=1e-15)
    assert np.allclose(untracked, [4, 8], rtol=1e-15)
    # Nonuniform blocking changes the subevent weights; the physical parent
    # energy must be tracked separately from the projected daughter energy.
    assert np.max(abs(physical-original)) > 1e-6
    assert np.all(abs(physical-original) <= bound)
    defect_fast, bound_fast = factorized_parent_defect(f, pivots, ea, eb, raw, 2*raw)
    np.testing.assert_allclose(physical-original, defect_fast, rtol=1e-14, atol=1e-15)
    assert np.all(abs(defect_fast) <= bound_fast)
    assert np.all(bound_fast < bound)
    volume = np.array([1.,2.,3.,5.,7.,11.])
    A, B = convex_step_coefficients(f, pivots, ea, eb, raw, 2*raw, volume)
    np.testing.assert_allclose((1-f)*A, forward/volume, rtol=2e-15)
    np.testing.assert_allclose(f*B, reverse/volume, rtol=2e-15)
    h = .8/max(A+B)
    next_f = (1-h*(A+B))*f+h*A
    assert np.min(next_f)>=0 and np.max(next_f)<=1
    falling = np.array([.9, .6, .4, .2, .1, .01])
    monotone, bounds = factorized_parent_defect(falling, pivots, ea, eb, raw, 2*raw)
    assert monotone[0] > 0. and monotone[1] < 0.
    np.testing.assert_allclose(abs(monotone), bounds, rtol=2e-15)
    # Uniform occupation makes the positive weights independent of projection.
    forward, reverse, physical, _, original, _ = deposit(np.full_like(pivots,.2), pivots, ea, eb, raw, 2*raw)
    expected = np.array([.8**2, 2*.2**2])
    np.testing.assert_allclose([forward.sum(), reverse.sum()], 2*sum(raw[keep])*expected, rtol=2e-15)
    np.testing.assert_allclose(physical, (raw[keep]@(ea[keep]+eb[keep]))*expected, rtol=2e-15)
    np.testing.assert_allclose(original, physical, rtol=2e-15)
    # No-go at a Pauli boundary: pair energy .3 is outside the support
    # of the only admissible forward subevent (upper, upper), energy .4.
    ea = eb = np.array([.15])
    add, _, daughter, _, parent, bound = deposit(
        np.array([1., 0.]), np.array([.1, .2]), ea, eb, np.ones(1), np.ones(1))
    assert add[0] == 0. and add[1] > 0.
    np.testing.assert_allclose([daughter[0], parent[0]], [.1, .075], rtol=2e-15)
    np.testing.assert_allclose((daughter-parent)[0], bound[0], rtol=2e-15)


def verify_smooth_refinement():
    t, w = np.polynomial.legendre.leggauss(160)
    ea = .3 + .16*t
    eb = .33 - .14*t**2 + .013*t
    out = []
    for bins in (32, 64, 128, 256):
        e = np.linspace(.10, .48, bins+1)
        f = 1/(1+np.exp(16*e-2))
        gap, upper = factorized_parent_defect(f, e, ea, eb, w, .5*w)
        brute = deposit(f, e, ea, eb, w, .5*w)
        np.testing.assert_allclose(gap, brute[2]-brute[4], rtol=2e-8, atol=2e-15)
        assert gap[0] > 0 and gap[1] < 0
        np.testing.assert_allclose(abs(gap), upper, rtol=2e-15)
        out.append(gap)
    v = abs(np.array(out))
    assert np.all((v[:-1]/v[1:] > 3.4) & (v[:-1]/v[1:] < 4.6))


class TestProjection(TestCase):
    def test_boundaries(self):
        verify_boundary_ledgers_and_no_go()

    def test_grid(self):
        verify_smooth_refinement()
