"""Positive two-daughter deposition and its exact projected energy defect."""
import numpy as np


def _real_array(value, name):
    arr = np.asarray(value)
    if arr.dtype.kind not in "biuf" or not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite and real")
    arr = np.asarray(arr, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must fit finite floating-point values")
    return arr


def _pivots(pivots):
    pivots = _real_array(pivots, "pivots")
    if (pivots.ndim != 1 or pivots.size < 2 or np.any(pivots < 0)
            or not np.all(pivots[1:] > pivots[:-1])):
        raise ValueError("pivots must be nonnegative, strictly increasing energies")
    return pivots


def _events(f, pivots, ea, eb, upstream, downstream):
    pivots = _pivots(pivots)
    f = _real_array(f, "occupation")
    if f.shape != pivots.shape or np.any((f < 0) | (f > 1)):
        raise ValueError("occupation must match pivots and be in [0, 1]")
    ea, eb, upstream, downstream = (
        _real_array(v, name) for v, name in zip(
            (ea, eb, upstream, downstream),
            ("ea", "eb", "upstream", "downstream"), strict=True))
    if ea.ndim != 1 or any(v.shape != ea.shape for v in (eb, upstream, downstream)):
        raise ValueError("event energies and directed weights must be equal-length vectors")
    if any(np.any(v < 0) for v in (ea, eb, upstream, downstream)):
        raise ValueError("event energies and directed weights must be nonnegative")
    return f, pivots, ea, eb, upstream, downstream


def project(energy, pivots):
    """Each admitted event energy is a positive convex combination of two cells."""
    pivots = _pivots(pivots)
    energy = _real_array(energy, "event energy")
    if np.any(energy < 0):
        raise ValueError("event energy must be nonnegative")
    return _project(energy, pivots)


def _project(energy, pivots):
    ok = (energy >= pivots[0]) & (energy <= pivots[-1])
    right = np.searchsorted(pivots, energy, side='right').clip(1, len(pivots) - 1)
    left = right - 1
    # Preserve small positive endpoint weights instead of subtracting a
    # rounded near-unity quotient from one. Clip excluded energies before
    # division, retaining their boundary weights without extrapolation.
    x = np.clip(energy, pivots[0], pivots[-1])
    span = pivots[right] - pivots[left]
    wl = (pivots[right] - x) / span
    wr = (x - pivots[left]) / span
    return ok, (left, right), (wl, wr)


def deposit(f, pivots, ea, eb, upstream, downstream):
    """Project an event pair, evaluating final/initial occupancy in each target."""
    f, pivots, ea, eb, upstream, downstream = _events(f, pivots, ea, eb, upstream, downstream)
    keepa, a, wa = _project(ea, pivots)
    keepb, b, wb = _project(eb, pivots)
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
    f, pivots, ea, eb, upstream, downstream = _events(f, pivots, ea, eb, upstream, downstream)
    def edge(e, g):
        ok, (l, r), (wl, wr) = _project(e, pivots)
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
    f, pivots, ea, eb, upstream, downstream = _events(f, pivots, ea, eb, upstream, downstream)
    volumes = _real_array(volumes, "volumes")
    if volumes.shape != pivots.shape or np.any(volumes <= 0):
        raise ValueError("volumes must match pivots and be strictly positive")
    keepa, a, wa = _project(ea, pivots)
    keepb, b, wb = _project(eb, pivots)
    gain, loss = np.zeros((2, len(f)))
    for ia, ca in zip(a, wa, strict=True):
        for ib, cb in zip(b, wb, strict=True):
            h = ca*cb*(keepa&keepb)
            for target, partner in ((ia, ib), (ib, ia)):
                gain += np.bincount(target, weights=h*upstream*(1.-f[partner]), minlength=len(f))
                loss += np.bincount(target, weights=h*downstream*f[partner], minlength=len(f))
    return gain/volumes, loss/volumes
