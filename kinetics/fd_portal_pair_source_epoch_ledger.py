"""Bracket production epochs on the prescribed late collisionless FD chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit

from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshift_first_order_pair_source import EDGES, directional_table
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi

ARCHIVE = 'aed702ad7505fc80c6c66aa6c453504ed65d52840934fa6a9e3569e6c9456840'


def partition(span, chart, source, nseg, order):
    """Return integrated positive directions per equal log-scale segment."""
    if not np.isfinite(span) or span <= 0. or nseg < 1:
        raise ValueError("Expected a positive time span and segment count")
    z, w = leggauss(order)
    edges = np.linspace(0., span, nseg + 1)
    rows = []
    error = 0.
    for left, right in zip(edges[:-1], edges[1:], strict=True):
        h = (right - left) / 2
        total = 0.
        for d, weight in zip((left + right) / 2 + h * z, h * w, strict=True):
            args = chart(d)
            if not np.isfinite(args[-1]) or args[-1] <= 0.:
                raise ArithmeticError("The chart measure must stay positive and finite")
            data, check = source(d, *args[:-1])
            data = np.asarray(data)
            if np.any(data < 0.) or not np.isfinite(data).all():
                raise ArithmeticError('Directional time series must be finite and nonnegative')
            total = total + data * (weight * args[-1])
            error = max(error, check)
        rows.append(total)
    return edges, np.array(rows), error


def quantile_bracket(contributions, edges, T, targets=(.5, .9, .99)):
    contributions = np.asarray(contributions, dtype=float)
    if contributions.shape != (len(edges) - 1,) or not np.isfinite(contributions).all():
        raise ValueError("Expected one finite contribution per time bin")
    sums = np.cumsum(contributions)
    if sums[-1] <= 0. or np.any(contributions < 0.):
        raise ValueError('Quantiles require a positive source measure')
    brackets = {}
    for x in targets:
        i = int(np.searchsorted(sums, x * sums[-1]))
        brackets[str(x)] = dict(dx=edges[i:i+2].tolist(), T_visible=[T(d) for d in edges[i:i+2]])
    return brackets


def run(eos, restart, old):
    for path, pin in ((eos, EOS), (restart, PIN), (old, ARCHIVE)):
        if sha256(path.read_bytes()).hexdigest() != pin:
            raise ValueError(f'Exact pinned input required: {path.name}')
    x0, T0, eta0, ld0, *_ = json.loads(restart.read_bytes())['live'][-1]
    reference = np.array(json.loads(old.read_bytes())['rates_per_original_dark_count'])
    D0 = np.exp(ld0)
    sm = StandardModel(eos)
    span = np.log(sm.state(T0)[2] / sm.state(.0107)[2])/3.
    n0 = evaluate(.9, 0., nodes=168)['n']
    ledgers = []
    configurations = [
        ((13, 36, 26), 65., 112, 16, 3),
        ((17, 44, 32), 70., 168, 16, 5),
        ((21, 52, 40), 75., 192, 32, 5),
    ]
    for orders, tail, nodes, nseg, order in configurations:
        portal = PositivePortal(orders, tail=tail)
        m = CombinedExpansion(sm, portal, nodes)

        def chart(d):
            T, e, ld = m.drift_chart([T0, eta0, ld0], d)
            H = hubble(sm.state(T)[0], m.bath([e, ld])['rho'])
            return T, np.exp(ld), np.exp(3*(x0+d)) / (n0*H)

        def source(d, T, D):
            def occupation(E):
                return expit(eta0 - np.sqrt(mchi**2 + np.maximum(E*E-mchi**2, 0.)*np.exp(2*d))/D0)
            return directional_table(portal, T, D, occupation, d, span, D0)

        z, rows, error = partition(span, chart, source, nseg, order)
        ledgers.append((z, rows, error))
    z, fine, _ = ledgers[-1]
    medium = ledgers[1][1]
    def receipts(rows):
        fractions, series = {}, {}
        for label, bands in [('all', slice(None)), ('q_gt_8', slice(4, None)), ('q_gt_32', slice(6, None))]:
            a = rows[:, :, bands, :].sum(axis=2)
            for j, moment in enumerate(('number', 'endpoint_kinetic', 'local_energy')):
                for i, direction in enumerate(('production', 'inverse')):
                    r = a[:, i, j]
                    fractions[f'{label}/{moment}/{direction}'] = np.cumsum(r)/sum(r)
                    series[f'{label}/{moment}/{direction}'] = r
        return fractions, series

    fractions, series = receipts(fine)
    coarse_fractions, _ = receipts(ledgers[0][1])
    medium_fractions, _ = receipts(medium)
    cdf_error = max(float(np.max(abs(v[1::2]-older[k]))) for k, v in fractions.items()
                    for older in (coarse_fractions, medium_fractions))
    scale = reference.sum(axis=1, keepdims=True)
    archive_error = np.max(abs(medium.sum(axis=0) - reference) / scale)
    active = reference > 1e-290
    fine_relative_error = np.max(abs(fine.sum(axis=0)[active]/reference[active] - 1.))
    temperatures = [chart(d)[0] for d in z]
    if (cdf_error > .003 or archive_error > 5e-12 or fine_relative_error > .01
            or not np.all(np.diff(temperatures) < 0.)):
        raise ArithmeticError(('Unresolved time/absolute ledger or broken archive closure',
                               cdf_error, archive_error, fine_relative_error))
    return dict(
        scope='First-order time-like production and inverse removal only; fixed prescribed chart, smooth q windows, no elastic source or nonlinear feedback.',
        eos_sha256=EOS, restart_sha256=PIN, archive_sha256=ARCHIVE, start_x=x0,
        smooth_edges=EDGES.tolist(), dx=z.tolist(), T_visible=temperatures,
        quadrature=[dict(portal_orders=o, cutoff=c, chart_nodes=n, time_bins=b, time_order=q)
                    for o,c,n,b,q in configurations],
        max_fine_relative_band_moment_difference_from_archive=float(fine_relative_error),
        max_archive_scaled_error=float(archive_error), max_shared_node_coarse_or_medium_cdf_difference=cdf_error,
        max_local_closure=max(r[2] for r in ledgers), time_bins_per_original_count=fine.tolist(),
        directions=['production','inverse'],
        moments=['number','kinetic redshifted to common endpoint','local total energy'],
        first_quarter_fraction={k: float(v[7]) for k,v in fractions.items()},
        first_half_fraction={k: float(v[15]) for k,v in fractions.items()},
        quantile_brackets={k:quantile_bracket(v, z, lambda d: chart(d)[0]) for k,v in series.items()},
    )


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('eos', 'restart', 'old'):
        p.add_argument(key, type=Path)
    print(json.dumps(run(**vars(p.parse_args())), indent=2, allow_nan=False))
