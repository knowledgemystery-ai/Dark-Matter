"""Decompose exact archived fixed-grid instantaneous rates into three channels."""
import argparse
import gzip
import json
import math
from hashlib import sha256
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model, pair_logits
from one_to_two_entropy_split_angle import quadrature, reset
from one_to_two_q_first_geometry_fixture import build

DATE = '2026-11-28'
Q = '63f60b7f1172bde9fde6d88d8be3e102905c6969c6f2a817ea1d8904fbb5599f'
S = 'b2224f0fa2cd859ae5afd7635aff48292dac77af9dd21234445392ee6b118b21'
QL = 'b64aca07d61b38a08c937eba8a39256e1c4dd2588b14802faae89968cf4ae39d'
SL = 'a62af91e8e3c222cdec2ee461cee050c5854250040a7b220b36594b1df1f21a1'
SOURCE = {
    'qE2': (
        (f'q-first-event-flow-{DATE}/order2-n8000.json.gz', Q, 'flow'),
        (f'q-and-angle-late-traces-{DATE}/qE2-16000.json.gz', QL, 'flow'),
    ),
    'split240': (
        (f'entropy-event-split-angle-{DATE}/refine2-8000.json.gz', S, 'finite_flow'),
        (f'q-and-angle-late-traces-{DATE}/split240-16000.json.gz', SL, 'flow'),
    ),
}
BANDS = (0., .001, .003, .01, .1, math.inf)


def exact_terminal(root, reference, time, steps):
    path, digest, inner = reference
    b = gzip.decompress((root/path).read_bytes())
    if sha256(b).hexdigest() != digest:
        raise ArithmeticError('Exact archived state changed')
    d = json.loads(b)[inner]
    if (d['seed'], d['tGamma'], d['n_steps']) != (.99, time, steps):
        raise ArithmeticError('Clock, temporal mesh or fermion initial condition differs')
    return np.asarray(d['terminal_state']), digest


def rate_budget(k, y):
    n = k.nq
    if y.shape != (2*n,) or not np.isfinite(y).all() or min(y)<0 or max(y[n:])>1:
        raise ArithmeticError('Exact archived occupation must be physical')
    fp, _ = pair_logits(y[:n], k.ip, k.wp, True)
    fc, blocked = pair_logits(y[n:], k.ic, k.wc, False)
    if blocked.any():
        raise ArithmeticError('Archived state must not contain mixed saturated stencils')
    a = k.parent_fermi
    spontaneous = k.rateprefactor * a * (1-fc)
    stimulated = spontaneous * fp
    inverse = k.rateprefactor * (1-a) * fc * fp
    net = k.rateprefactor * (a*(1-fc) + (a-fc)*fp)
    gross = spontaneous + stimulated + inverse
    native, native_gross, _ = k.event(y)
    decomp = spontaneous + stimulated - inverse
    tol = 4e-15
    if min(gross) <= 0 or np.max(abs(decomp - net)/gross) > tol or np.max(abs(native-net)/gross)>tol or np.max(abs(native_gross-gross)/gross)>tol:
        raise ArithmeticError('Local separated rates no longer reconstruct native event extents')

    def sum_region(mask):
        su, st, iv, ne, g = [float(np.sum(u[mask])) for u in (spontaneous, stimulated, inverse, net, gross)]
        if abs((su+st-iv)-ne)>tol*g:
            raise ArithmeticError('Signed regional event budget does not close')
        return dict(event_count=int(np.sum(mask)), spontaneous=su, stimulated=st, inverse=iv,
                    stable_net=ne, net_over_gross=ne/g, stimulated_over_inverse=st/iv)
    all_rates = sum_region(np.ones(len(net), dtype=bool))
    bands = [dict(q_lower=lo,q_upper=hi if math.isfinite(hi) else None,
                  **sum_region((k.qphi>=lo)&(k.qphi<hi)))
             for lo,hi in zip(BANDS[:-1],BANDS[1:],strict=True)]
    if sum(x['event_count'] for x in bands) != len(net):
        raise ArithmeticError('All positive event weights must fall into exactly one q band')
    if abs(sum(x['stable_net'] for x in bands)-all_rates['stable_net'])>tol*float(np.sum(gross)):
        raise ArithmeticError('Total stable net does not close across direct-q bands')
    return dict(all=all_rates,physics_q_bands=bands)


def run(results):
    cases = []
    for family, refs in SOURCE.items():
        k = build(2) if family=='qE2' else reset(model(2), *quadrature(2))
        if k.nq!=180:
            raise ArithmeticError('Only common chart, 180 shells, is certified here')
        for ref,time,steps in zip(refs,(.01,.02),(8000,16000),strict=True):
            y,digest=exact_terminal(results,ref,time,steps)
            cases.append(dict(family=family,tGamma=time,source_sha256=digest,**rate_budget(k,y)))
    return dict(scope='Instantaneous fixed-bath direct-event rate audit on archived states, not accumulated flow or physical saturation.',receiving_shells=180,cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
