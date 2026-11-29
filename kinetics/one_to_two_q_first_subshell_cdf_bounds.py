"""Sharp CDF bounds when only nonnegative mass inside each reported shell is known."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import CUTS, rd

GRID = 'f56068612c53e1f2b30df7ca89a58f78e01c63f25bb49970cf7d35b0220f261a'
D = '2026-11-28'


def interval(edges, mass, q):
    left,right=edges[:-1],edges[1:]
    return float(mass[right<=q].sum()), float(mass[left<q].sum())


def run(results):
    r,_=rd(results/f'one-to-two-q-first-receiving-flow-{D}.json',GRID)
    rows=[]
    for ref in r['charts']:
        n=ref['receiving_shells']
        if n==180:
            k=model(2)
            name=f'q-and-angle-late-traces-{D}/qE2-16000.json.gz'
        else:
            k=build(2,receiving_n=n)
            name=f'q-first-receiving-flow-{D}/s{n}-n16000.json.gz'
        t=ref['clocks'][-1]
        raw,_=rd(results/name,t['raw_sha256'])
        y=np.asarray(raw['flow']['terminal_state'])
        if y.shape!=(2*n,) or not np.isfinite(y).all() or min(y)<0:
            raise ArithmeticError('Original accepted state and receiving chart required')
        mass=k.phi_volume*y[:n]
        if abs(float(mass.sum())/t['generated']-1)>2e-14:
            raise ArithmeticError('Wrong terminal generated number')
        row=[]
        for q,v in zip(CUTS,t['fractional_shell_cumulative_shares'],strict=True):
            lo,hi=interval(k.edges,mass/mass.sum(),q)
            if lo-3e-15>v or hi+3e-15<v:
                raise ArithmeticError('Fractional assumed CDF must lie inside the support bounds')
            row.append(dict(q=q,lower=lo,upper=hi,fractional_shell_estimate=v))
        rows.append(dict(receiving_shells=n,cdf=row))
    pairs=[]
    for a,b in zip(rows[:-1],rows[1:],strict=True):
        pairs.append(dict(receivers=[a['receiving_shells'],b['receiving_shells']],cuts=[
            dict(q=p['q'],increase_has_disjoint_bounds=j['lower']>p['upper'],
                 decrease_has_disjoint_bounds=p['lower']>j['upper'])
            for p,j in zip(a['cdf'],b['cdf'],strict=True)]))
    return dict(scope='Sharp nonnegative support-only CDF bounds at tGamma=.02. The two-moment constraints are intentionally not added because these archived scalar shell totals do not encode a within-shell distribution.',
                exact_receiving_receipt=GRID,cases=rows,pair_order_certified_without_subshell_assumption=pairs)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
