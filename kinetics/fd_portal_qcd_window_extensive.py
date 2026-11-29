"""Independently integrate comoving state variables and check the QCD-window pilot."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from fd_portal_fast_clock_tail_conserved_coordinates import integrate
from fd_portal_qcd_window_switch_off import (
    EOS, PIN, CombinedExpansion, PositivePortal, StandardModel,
)


def extensive(eos, prior):
    raw = prior.read_bytes()
    if sha256(raw).hexdigest() != PIN or sha256(eos.read_bytes()).hexdigest() != EOS:
        raise ValueError('Exact continuation and normalized EOS inputs required')
    d = np.array(json.loads(raw)['rows'][-1]['points'][-1])
    x = d[0] + np.arange(17)*.06
    c = CombinedExpansion(StandardModel(eos), PositivePortal((17,44,32)), 168)
    return integrate(c, d, x, maximum_step=.010)


def compare(direct, independent):
    b = json.loads(direct.read_bytes())
    c = json.loads(independent.read_bytes())
    if b['prior_sha256'] != PIN or b['eos_sha256'] != EOS:
        raise ValueError('Wrong direct input provenance')
    u = np.asarray(b['live'])
    v = np.asarray([[r['log_a'],*r['state'],r['relative_entropy_added'],r['normalized_work'],
                     r['comoving_number_ratio']-1.] for r in c])
    if u.shape != (17, 8) or v.shape != (17, 7) or list(v[:,0]) != list(u[:,0]):
        raise ValueError('Require both complete trajectories on identical outputs')
    discrepancy = np.max(abs(v-u[:,(0,1,2,3,5,6,7)]),axis=0)
    ledgers = np.max([r['entropy_energy_absolute_defects'] for r in c],axis=0)
    if max(discrepancy) > 8e-8 or max(ledgers) > 2e-7:
        raise ArithmeticError(('Independent extensive trajectory disagreement',discrepancy,ledgers))
    return dict(**b, independent_extensive=dict(states=c, selected_intensive_fields=[0,1,2,3,5,6,7],
                maximum_comparison_defects=discrepancy.tolist(), maximum_ledger_defects=ledgers.tolist()))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    choices = p.add_subparsers(dest='mode', required=True)
    n = choices.add_parser('integrate')
    n.add_argument('eos', type=Path)
    n.add_argument('prior', type=Path)
    a = choices.add_parser('compare')
    a.add_argument('direct', type=Path)
    a.add_argument('independent', type=Path)
    opt = vars(p.parse_args())
    name = opt.pop('mode')
    print(json.dumps((extensive if name=='integrate' else compare)(**opt),indent=2,allow_nan=False))
