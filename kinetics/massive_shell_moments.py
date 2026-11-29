"""Comoving moments for a piecewise-constant occupation on momentum shells.

All momenta and mass are in units of the same Tref proportional to 1/a.
Weights omit the common species degeneracy factor g/(2*pi**2).
No quadrature across shell boundaries or division by near-rest energy intervals.
"""
import numpy as np

_NODES, _WEIGHTS = np.polynomial.legendre.leggauss(32)


def shell_weights(q_edges, mu):
    """Return number, energy, three times pressure, and trace weights.

    The binary64 reference requires normal positive number and energy
    weights and a finite positive mean energy in every shell. Reject
    unresolved or overflowing weights rather
    than provide a false zero or infinity to downstream shell means.
    Pressure and trace may legitimately underflow; no relative accuracy is
    promised for subnormal outputs or arbitrarily extreme scale ratios.
    """
    q = np.asarray(q_edges, dtype=float)
    if (q.ndim != 1 or q.size < 2 or not np.all(np.isfinite(q))
            or q[0] < 0 or not np.all(np.diff(q) > 0)
            or not np.isfinite(mu) or mu < 0):
        raise ValueError("require finite increasing nonnegative edges and mass")
    a, b = q[:-1], q[1:]
    d = b - a
    try:
        with np.errstate(over="raise", invalid="raise", divide="raise", under="ignore"):
            return _shell_weights(a, b, d, mu)
    except FloatingPointError as exc:
        raise ValueError("shell moments exceed the binary64 reference domain") from exc


def _require_normal_positive(w, label):
    if np.any(~np.isfinite(w)) or np.any(w < np.finfo(float).tiny):
        raise ValueError(f"{label} weights require finite positive normal binary64 values")


def _shell_weights(a, b, d, mu):
    number = d * ((b*b + a*b + a*a) / 3)
    _require_normal_positive(number, "number")
    if mu == 0:
        # Divide before the final multiply; q^4 may overflow even when q^4/4 does not.
        energy = d * ((a+b) / 4) * (a*a+b*b)
        _require_normal_positive(energy, "energy")
        _require_normal_positive(energy / number, "mean energy")
        return number, energy, energy.copy(), np.zeros_like(energy)
    # Subdivide broad cells across the relativistic transition; no independent
    # subdivisions of the pressure and energy moments (keep a common rule).
    energy, pressure3, trace = (np.zeros_like(a) for _ in range(3))
    left = a.copy()
    live = np.arange(a.size)
    while live.size:
        lo = left[live]
        hi = b[live]
        scale = np.maximum(lo, mu)
        cut = hi.copy()
        subdivide = scale < hi / 8
        cut[subdivide] = 8 * scale[subdivide]
        half = (cut - lo) / 2
        p = lo[:, None] + half[:, None] * (_NODES[None, :] + 1)
        eps = np.hypot(p, mu)
        m = half[:, None] * _WEIGHTS[None, :] * p**2
        energy[live] += np.sum(m * eps, axis=1)
        pressure3[live] += np.sum(m * (p/eps) * p, axis=1)
        trace[live] += np.sum(m * (mu/eps) * mu, axis=1)
        left[live] = cut
        live = live[cut < hi]
    _require_normal_positive(energy, "energy")
    _require_normal_positive(energy / number, "mean energy")
    if np.any(~np.isfinite(pressure3)) or np.any(~np.isfinite(trace)):
        raise ValueError("nonfinite pressure or trace weights")
    return number, energy, pressure3, trace
