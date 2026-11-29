"""Separate spontaneous injection and paired Bose response on archived snapshots."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_conservative import BothMassive
from one_to_two_both_massive_shape_envelope import DATE,EARLY,FLOW,read
from one_to_two_entropy_event_trial import pair_logits


def split(k,state):
    n=k.nq;y=np.asarray(state)
    a,b=k.parent_fermi,k.rateprefactor
    p,_=pair_logits(y[:n],k.ip,k.wp,True)
    c,block=pair_logits(y[n:],k.ic,k.wc,False)
    f=b*a*(1-c)
    coef=a-c
    forced=b*coef*p
    net,g,o=k.event(y)
    identity=float(np.max(abs(f+forced-net)/g))
    if block.any() or o.any() or identity>3e-14:
        raise ArithmeticError('Direct decomposition must recover each archived signed event')
    def col(mask):
        F=float(np.sum(f[mask])); B=float(np.sum(forced[mask]))
        return dict(spontaneous=F,stimulated_forward_minus_inverse=B,
                    net=float(np.sum(net[mask])),cancelled_fraction=-B/F)
    pos=coef>0
    return dict(event_count=len(b),initial_or_snapshot_positive_gain_events=int(np.count_nonzero(pos)),
         positive_event_geometry_weight_fraction=float(np.sum(b[pos])/np.sum(b)),
         minimum_donor_change_vs_seed=float(min(y[n:]-k.seed()[n:])),
         min_and_max_gain_coefficient=[float(min(coef)),float(max(coef))],
         relative_event_decomposition_residual=identity,all=col(slice(None)),cold_q003=col(k.qphi<.003))


def run(results,early):
    main=read(results/f'one-to-two-both-massive-fixed-flow-{DATE}.json',FLOW)
    source=results/f'both-massive-fixed-flow-{DATE}'
    out=[]
    for u in (.001,.05):
        case=next(a for a in main['cases'] if a['scalar_over_M']==u);raw=case['rows'][-1]
        k=BothMassive(u)
        m=read(early/f'u{round(u*1000)}-n16000-i8000.json.gz',EARLY[u])
        z=read(source/f'u{u}-n16000.json',raw['raw_sha256'])
        if m['identity']!=z['identity'] or m['clocks']!=[z['clocks'][0]]:
            raise ArithmeticError('Exact common initial-to-late experiment')
        rows=[dict(tGamma=t,**split(k,y)) for t,y in ((0.,k.seed()),(.01,m['state']),(.02,z['terminal_state']))]
        if abs(rows[-1]['cold_q003']['net']-raw['clocks'][-1]['direct_cold_rate_q003'])>2e-12:
            raise ArithmeticError('Independent late direct cut must reclose')
        out.append(dict(scalar_over_M=u,early_sha256=EARLY[u],terminal_sha256=raw['raw_sha256'],snapshots=rows))
    return dict(scope='Frozen-state event decomposition at three snapshots, not an all-time monotonicity theorem or physical model.',
                exact_flow_sha256=FLOW,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path);p.add_argument('--early',type=Path)
    q=p.parse_args();print(json.dumps(run(q.results,q.early or q.results/f'both-massive-fixed-flow-{DATE}'),indent=2,allow_nan=False))
