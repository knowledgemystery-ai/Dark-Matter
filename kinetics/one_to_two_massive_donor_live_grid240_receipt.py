"""Exact two-bath-by-two-chart comparison on matched time refinements."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_live_grid240 import MassiveClosed240,admit,CLOCK,PARENT

Y='2026-11-29'
H240='b02683955fc92c3a2dad01edd9ae6a02eef8b4560d3b85f5e0cb8a432c00a32f'
C180='f8bc152f0be0290cca9e4c6a93150041de67ccc030b802e8b90779547b3108da'


def read(p):
    b=p.read_bytes()
    return json.loads(b),sha256(b).hexdigest()


def run(p,ref):
    h,hs=read(ref/f'one-to-two-massive-donor-adapted-grid-{Y}.json')
    c,cs=read(ref/f'one-to-two-massive-donor-closed-90-{Y}.json')
    st,ds=read(ref/f'one-to-two-massive-donor-adapted-grid-static-{Y}.json')
    if (hs,cs)!=(H240,C180) or ds!=h['static_sha256']:
        raise ArithmeticError('Exact finite held G240 and closed G180 receipts')
    a=MassiveClosed240();k=a.k;n=k.nq;source=a.seed();chk=admit(a)
    out=[]
    for i,steps in enumerate((8000,16000)):
        z,s=read(p/f'one-to-two-massive-donor-closed-g240-n{steps}-{Y}.json')
        if z['identity']['closed_parent_shells']!=PARENT or z['identity']['steps']!=steps or z['identity']['admission']!=chk:
            raise ArithmeticError('Raw branch identity mismatch')
        if chk['event_chart']!=st['cases']['G240_o2']:
            raise ArithmeticError('Matched receiving event support required')
        v=np.asarray(z['state'])
        N,D,P,E=a.balances(v-source)
        e,l=z['clocks']
        d,r,g=a.derivative(v)
        direct=float(np.sum(r[k.qphi<.003]))
        if ([e['tGamma'],l['tGamma']]!=[CLOCK/2,CLOCK] or not np.isfinite(v).all() or min(v)<0 or max(v[n:])>1
            or max(abs(N+P),abs(D+P),abs(E),abs(N-l['scalar_N']),abs(direct-l['direct_cold_rate_q003']))>2e-12):
            raise ArithmeticError('Exact raw budget and direct cold rate')
        if not (l['entropy_increase']>e['entropy_increase']>0 and l['cold_N_q003']<e['cold_N_q003']
                and l['total_N_rate']>0>l['cold_rate_q003'] and direct<0
                and max(e['limiter_fraction'],l['limiter_fraction'])<1e-9):
            raise ArithmeticError('Closed clocks must preserve entropy and discriminate the signed cold loss')
        comparisons=[]
        for cc,hc,cr,gc in zip(z['clocks'],h['rows']['2'][i]['clocks'],c['cases'][i]['matched_clocks'],
                              c['cases'][i]['cold_closed_number_endpoints'],strict=True):
            ratios=[cr['closed_over_held'],cc['scalar_N']/hc['N']]
            interact=ratios[1]/ratios[0]
            if not .45<min(ratios)<=max(ratios)<.56 or abs(interact-1)>.025:
                raise ArithmeticError('Half-yield and chart/closure interaction gates')
            comparisons.append(dict(tGamma=cc['tGamma'],N_closed_180=cr['scalar_N'],
                N_held_180=cr['held_parent_number'],N_closed_240=cc['scalar_N'],N_held_240=hc['N'],
                cold_N_closed_180=gc,cold_N_closed_240=cc['cold_N_q003'],closed_over_held_180_240=ratios,
                multiplicative_chart_closure_interaction=interact))
        out.append(dict(steps=steps,raw_sha256=s,recomputed_late_direct_cold_rate=direct,
                        late_total_rate=float(np.sum(d[:n]*k.phi_volume)),clocks=comparisons))
    late=abs(out[1]['clocks'][-1]['N_closed_240']/out[0]['clocks'][-1]['N_closed_240']-1)
    if late>1e-4:raise ArithmeticError('Both uniform time levels required')
    return dict(scope='Massive .9 two receiving charts, held vs closed parent, fixed width; no physical abundance.',
                anchors=[hs,cs],two_time_late_relative_change=late,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('p',type=Path);p.add_argument('--reference',type=Path)
    a=p.parse_args();print(json.dumps(run(a.p,a.reference or a.p),indent=2,allow_nan=False))
