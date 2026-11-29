"""Support-only momentum bounds for two retained scalar masses at both clocks."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_conservative import BothMassive
from one_to_two_massive_donor_adapted_grid import AdaptedMass
from one_to_two_q_first_subshell_cdf_bounds import interval

DATE='2026-11-29'
FLOW='086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b'
ZERO='44e9ec5e9aae1b3a886d8f017d819256fe2d1da23e71e11a0702914714fbe9c3'
EARLY={.001:'fd5d8ccb7ff7e5132fa8f7b4a1416fcd43425d0a88fd07933dd72b94d2f2136f',
       .05:'ef517dfeca9a7b5d2766ac735980bd0b09c3cc665e6ae67b43622b0e25d5f98e'}
CUTS=(.001,.003,.01,.1)


def read(p,expected):
    b=p.read_bytes()
    if p.suffix=='.gz':b=gzip.decompress(b)
    if sha256(b).hexdigest()!=expected:raise ArithmeticError('Exact archived state required')
    return json.loads(b)


def bound(k,state,record,qkey):
    n=k.nq;x=np.asarray(state); a,b=k.edges[:-1],k.edges[1:]
    if x.shape!=(2*n,) or not np.isfinite(x).all() or x.min()<0 or x[n:].max()>1:
        raise ArithmeticError('Physically admissible shell counts')
    m=x[:n]*k.phi_volume; N=float(m.sum())
    if not N>0 or abs(N/record[qkey]-1)>3e-14:
        raise ArithmeticError('Archived count must match state')
    z=m/N;i=int(np.searchsorted(np.cumsum(z),.5))
    c=[dict(q=q,absolute=list(interval(k.edges,m,q)),fraction=list(interval(k.edges,z,q))) for q in CUTS]
    u=c[1]['absolute']
    if not u[0]<=record['cold_N_q003']<=u[1]:
        raise ArithmeticError('Prior reconstruction must lie inside the support-only envelope')
    return dict(N=N,cuts=c,median_support=[a[i],b[i]],mean_support=[float(a@z),float(b@z)])


def run(results,early):
    ref=read(results/f'one-to-two-both-massive-fixed-flow-{DATE}.json',FLOW)
    zero=read(results/f'one-to-two-massive-donor-adapted-g240-o2-n16000-{DATE}.json',ZERO)
    anchor=bound(AdaptedMass(240,2),zero['terminal_state'],zero['clocks'][-1],'N')
    data=results/f'both-massive-fixed-flow-{DATE}'
    rows=[]
    for a in ref['cases']:
        u=a['scalar_over_M'];k=BothMassive(u)
        core=a['rows'][-1]
        beg=read(early/f'u{round(u*1000)}-n16000-i8000.json.gz',EARLY[u])
        end=read(data/f'u{u}-n16000.json',core['raw_sha256'])
        if beg['step']!=8000 or beg['identity']!=end['identity'] or beg['clocks']!=[end['clocks'][0]]:
            raise ArithmeticError('Same deliberate finite-time history')
        first=bound(k,beg['state'],beg['clocks'][0],'N')
        last=bound(k,end['terminal_state'],end['clocks'][-1],'N')
        b=first['cuts'][1]['absolute'];c=last['cuts'][1]['absolute']
        rows.append(dict(scalar_over_M=u,early=first,late=last,early_raw_sha256=EARLY[u],
            cold_q003_absolute_change_interval=[c[0]-b[1],c[1]-b[0]]))
    a,b=rows
    r=b['late']['cuts'][1]['absolute'];z=anchor['cuts'][1]['absolute']
    lo=max(0.,b['late']['mean_support'][0]-max(anchor['mean_support'][1],a['late']['mean_support'][1]))
    return dict(scope='Support-only envelopes on exact retained G240 shell counts, no assumed within-shell density or convergence.',
         exact_flow_sha256=FLOW,exact_zero_sha256=ZERO,zero_scalar_late=anchor,finite=rows,
         late_cold_large_to_massless_absolute_interval=[r[0]/z[1],r[1]/z[0]],
         lower_bound_on_normalized_W1_large_vs_either_light=lo)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    p.add_argument('--early',type=Path)
    o=p.parse_args();print(json.dumps(run(o.results,o.early or o.results/f'both-massive-fixed-flow-{DATE}'),indent=2,allow_nan=False))
