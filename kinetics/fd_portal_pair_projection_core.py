"""Positive two-daughter deposition and its exact projected energy defect."""
import numpy as np


def project(energy, pivots):
    """Each admitted event energy is a positive convex combination of two cells."""
    ok = (energy >= pivots[0]) & (energy <= pivots[-1])
    right = np.searchsorted(pivots, energy, side='right').clip(1, len(pivots) - 1)
    left = right - 1
    frac = ((energy-pivots[left])/(pivots[right]-pivots[left])).clip(0., 1.)
    return ok, (left, right), (1.-frac, frac)


def deposit(f, pivots, ea, eb, upstream, downstream):
    """Project an event pair, evaluating final/initial occupancy in each target."""
    keepa, a, wa = project(ea, pivots)
    keepb, b, wb = project(eb, pivots)
    keep = keepa & keepb
    untracked = np.array([upstream[~keep].sum(), downstream[~keep].sum()])
    forward, reverse = np.zeros((2, len(f)))
    physical, original, mismatch_bound = np.zeros((3, 2))
    for ia, ca in zip(a, wa, strict=True):
        fa = f[ia]
        for ib, cb in zip(b, wb, strict=True):
            fb = f[ib]
            h = ca*cb*keep
            add = h*upstream*(1.-fa)*(1.-fb)
            remove = h*downstream*fa*fb
            for i in (ia, ib):
                forward += np.bincount(i, weights=add, minlength=len(f))
                reverse += np.bincount(i, weights=remove, minlength=len(f))
            local = pivots[ia]+pivots[ib]
            physical += np.array([add@local, remove@local])
            exact = ea+eb
            original += np.array([add@exact, remove@exact])
            gap = abs(pivots[ia]-ea)+abs(pivots[ib]-eb)
            mismatch_bound += np.array([add@gap, remove@gap])
    return forward, reverse, physical, untracked, original, mismatch_bound


def factorized_parent_defect(f, pivots, ea, eb, upstream, downstream):
    """Exact excess and a sharper local slope bound for the same projection."""
    def edge(e, g):
        ok, (l, r), (wl, wr) = project(e, pivots)
        avg = wl*g[l] + wr*g[r]
        length = pivots[r]-pivots[l]
        # For a two-point convex projection, interpolation of g times the
        # energy displacement is exactly the secant slope times the variance.
        cov = (g[r]-g[l])*wl*wr*length
        return ok, avg, cov

    defect = []
    bound = []
    for g, raw in ((1.-f, upstream), (f, downstream)):
        ka, ga, ca = edge(ea, g)
        kb, gb, cb = edge(eb, g)
        weight = raw*(ka&kb)
        defect.append(weight@(ca*gb + ga*cb))
        bound.append(weight@(abs(ca)*gb + ga*abs(cb)))
    return np.array(defect), np.array(bound)


def convex_step_coefficients(f, pivots, ea, eb, upstream, downstream, volumes):
    """Per-cell positive gain and loss coefficients, including identical pivots."""
    keepa, a, wa = project(ea, pivots)
    keepb, b, wb = project(eb, pivots)
    gain, loss = np.zeros((2, len(f)))
    for ia, ca in zip(a, wa, strict=True):
        for ib, cb in zip(b, wb, strict=True):
            h = ca*cb*(keepa&keepb)
            for target, partner in ((ia, ib), (ib, ia)):
                gain += np.bincount(target, weights=h*upstream*(1.-f[partner]), minlength=len(f))
                loss += np.bincount(target, weights=h*downstream*f[partner], minlength=len(f))
    return gain/volumes, loss/volumes
