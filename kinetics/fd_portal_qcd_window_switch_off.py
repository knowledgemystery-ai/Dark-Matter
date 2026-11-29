"""Contrast residual FD portal feedback with a deliberately switched-off trajectory."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_direct_expansion_tracking_continuation import follow
from fd_portal_direct_late_tail_local_sources import sources
from sm_dark_entropy_exchange_reference import StandardModel

PIN = 'e83a57a475ace1b1e361d5bcf822614c0e5da16e19b74dcf2791edc309e62cbf'
EOS = '906d2b43bfd925c65aea3ff25ce2840cf5da7a49fcf31d8190199ae1004168ad'


class Off(CombinedExpansion):
    def collision(self, *unused):
        return np.zeros(2), 0.


def run(eos, prior):
    raw = prior.read_bytes()
    if sha256(raw).hexdigest() != PIN or sha256(eos.read_bytes()).hexdigest() != EOS:
        raise ValueError('Exact continuation and normalized EOS inputs required')
    old = json.loads(raw)
    assert [row['operator'] for row in old['rows']] == ['timelike', 'combined']
    begin = np.array(old['rows'][-1]['points'][-1])
    x = begin[0] + np.arange(17)*.06
    sm = StandardModel(eos)
    p = PositivePortal((13, 36, 26))
    q = PositivePortal((17, 44, 32))
    a, b = CombinedExpansion(sm, p, 112), CombinedExpansion(sm, q, 168)

    # Independent integration rules for the active combined kernel.
    low, lw = follow(a, begin, x, 'BDF', 2e-10, maximum_step=.006)
    live, lv = follow(b, begin, x, 'Radau', 3e-11, maximum_step=.004)
    closure = np.max(abs(low-live), axis=0)
    if max(closure) > 2e-7:
        raise ArithmeticError('Direct window not resolved across solvers and quadratures')
    passive, op = follow(Off(sm, q, 168), begin, x, 'DOP853', 3e-11, maximum_step=.004)

    # Exact collision-off thermodynamic inversion, not a temperature power law.
    def collisionless(xx):
        return b.drift_chart(begin[1:4], xx-begin[0])

    charts = np.array([collisionless(xx) for xx in x])
    os = float(np.max(abs(charts-passive[:, 1:4])))
    if os > 2e-8 or max(abs(passive[:, 7]-begin[7])) > 5e-13:
        raise ArithmeticError('Collision-off invariant controls')

    # Evaluate unused collision sources on the passive history. Unlike the
    # live solution, this calculation does not feed those sources into T or eta.
    def observe(xx, z):
        return sources(b, [xx, *z])

    def path_integrals(m):
        g, w = leggauss(m)
        pieces = []
        for left, right in zip(x[:-1], x[1:], strict=True):
            half = (right-left)/2
            u = (left+right)/2 + half*g
            pieces.append(half*(w@np.array([observe(xx, collisionless(xx)) for xx in u])))
        return np.array(pieces)

    low_probe, held_probe = path_integrals(4), path_integrals(8)
    p_err = np.max(abs(np.cumsum(low_probe-held_probe, axis=0)), axis=0)
    if max(p_err) > 3e-7:
        raise ArithmeticError('Passive direct-current replay not resolved')
    actual = np.array([observe(xx, point[1:4]) for xx, point in zip(x,live,strict=True)])
    if np.min(actual[:,2]) < -2e-12 or np.min(np.diff(live[:,5])) < -2e-12:
        raise ArithmeticError('Entropy nonnegativity')
    return dict(scope='Finite restricted charged-lepton vacuum model; comparison with an intentionally stopped collision trajectory.',
                prior_sha256=PIN, eos_sha256=EOS, independent_state_defect=closure.tolist(),
                maximum_ledger_defects=[lw.tolist(), lv.tolist(), op.tolist()],
                off_chart_max_error=os, live=live.tolist(), off=passive.tolist(),
                live_source_fields=['count_per_log_a','dark_heat_per_log_a','entropy_per_log_a'],
                live_source=actual.tolist(), passive_replay_per_interval=held_probe.tolist(),
                passive_replay_max_cumulative_rule_change=p_err.tolist(),
                live_tail_count=float(live[-1,7]-begin[7]), live_tail_entropy=float(live[-1,5]-begin[5]),
                passive_replay_tail_total=held_probe.sum(axis=0).tolist(),
                live_minus_off_terminal=(live[-1]-passive[-1]).tolist())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos', type=Path)
    p.add_argument('prior', type=Path)
    print(json.dumps(run(**vars(p.parse_args())), indent=2, allow_nan=False))
