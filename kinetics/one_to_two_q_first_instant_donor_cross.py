"""Swap only donor occupations on archived scalar states, not complete trajectories."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model, pair_logits
from one_to_two_entropy_split_angle import quadrature, reset
from one_to_two_fixed_bath_late_rate_budget import SOURCE, exact_terminal
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import rd

D='2026-11-28'
RATE='43aa5dbf0540cce75a48e9318ef159a0bdd1fa0ceedbb99cc89495437abd0dc4'


def run(results):
    A,_=rd(results/f'one-to-two-fixed-bath-late-rate-budget-{D}.json',RATE)
    rows=[]
    for family,refs in SOURCE.items():
        k=build(2) if family=='qE2' else reset(model(2),*quadrature(2))
        n=k.nq
        initial=daughter_seed(k,.99)
        for ref,t,steps in zip(refs,(.01,.02),(8000,16000),strict=True):
            y,h=exact_terminal(results,ref,t,steps)
            fc,b=pair_logits(y[n:],k.ic,k.wc,False)
            fc0,b0=pair_logits(initial,k.ic,k.wc,False)
            f,_=pair_logits(y[:n],k.ip,k.wp,True)
            if b.any() or b0.any():
                raise ArithmeticError('Unexpected ambiguous stencil on exact positive terminal')
            same_scalar_with_initial=np.r_[y[:n],initial]
            cur,g,_=k.event(y); frozen,g0,_=k.event(same_scalar_with_initial)
            d=-k.rateprefactor*(k.parent_fermi+f)*(fc-fc0)
            if np.max(abs((cur-frozen)-d)/np.maximum(g+g0,1e-100))>4e-15:
                raise ArithmeticError('Analytic differential does not match native counterfactual')
            narrow=k.qphi<.003
            v=next(x for x in A['cases'] if x['family']==family and x['tGamma']==t)
            net=float(np.sum(cur)); base=float(np.sum(frozen)); feedback=float(np.sum(d))
            h0=float(np.sum(d[narrow])); want=v['all']['stable_net']
            if abs(net/want-1)>2e-12 or abs(base+feedback-net)>2e-12*abs(net):
                raise ArithmeticError('Archived signed total does not close')
            rows.append(dict(family=family,tGamma=t,archive_sha256=h,instantaneous_actual_scalar_rate=net,
                 same_scalar_initial_donor_rate=base,actual_over_initial_donor_at_same_scalar=net/base,
                 delta_due_to_current_donor=feedback,delta_at_direct_q_lt_003=h0,
                 direct_q_lt_003_share_of_signed_delta=h0/feedback,
                 delta_positive=float(np.maximum(d,0).sum()),delta_negative=float(np.minimum(d,0).sum())))
    return dict(scope='Same archived full scalar state re-evaluated with its own current or exact projected initial donor. Instantaneous intervention, before any further evolution; no abundance inference.',
                exact_unchanged_rate_receipt=RATE,cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
