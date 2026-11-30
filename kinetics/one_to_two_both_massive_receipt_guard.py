"""Fail-closed clock domains and terminal cold count for the dual-mass receipts."""
import math

import numpy as np


_FIELDS = ('tGamma', 'N', 'cold_N_q003', 'total_N_rate',
           'direct_cold_rate_q003', 'ledger_relative_over_gross', 'limiter_fraction')


def validate_retained_clocks(k, y, clocks):
    """Reclose the terminal cut with the same piecewise-constant shell measure.

    The first clock has no state in these receipts: only its domain is checked.
    This is an arithmetic/provenance gate, not a new physical convergence test.
    """
    n = k.nq
    if y.shape != (2*n,) or not np.isfinite(y).all() or y.min() < 0 or y[n:].max() > 1:
        raise ArithmeticError('Finite admissible dual-mass terminal state required')
    if not isinstance(clocks, list) or len(clocks) != 2:
        raise ArithmeticError('Exactly two retained clocks required')
    for c, t in zip(clocks, (.01, .02), strict=True):
        if not isinstance(c, dict) or any(type(c.get(key)) not in (int, float) or
                                         not math.isfinite(c[key]) for key in _FIELDS):
            raise ArithmeticError('Finite numeric retained clock fields required')
        if (c['tGamma'] != t or not 0 < c['cold_N_q003'] <= c['N'] or
                not 0 <= c['ledger_relative_over_gross'] <= 2e-8 or
                not 0 <= c['limiter_fraction'] <= 1):
            raise ArithmeticError('Invalid retained clock domain')
    a, b = k.edges[:-1], k.edges[1:]
    hi = np.minimum(.003, b)
    # Integrate the occupied fraction of the crossing cell, not its midpoint.
    cut_volume = np.maximum(hi-a, 0.)*(hi*hi+hi*a+a*a)/(6*math.pi**2)
    cold = math.fsum(float(f)*float(v) for f, v in zip(y[:n], cut_volume, strict=True))
    if not math.isclose(cold, clocks[-1]['cold_N_q003'], rel_tol=2e-12, abs_tol=0.):
        raise ArithmeticError('Terminal cold count does not reclose from retained state')
