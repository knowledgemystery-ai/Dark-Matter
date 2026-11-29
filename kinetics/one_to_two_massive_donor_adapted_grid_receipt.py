"""Validate both q/E orders and time resolutions against a fixed-event G240 anchor."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_adapted_grid import AdaptedMass,audit

YEAR='2026-11-29'
ROOT='one-to-two-massive-donor-adapted'
FIXED='d6aedd37251e4e0450014367a44051d60de901349b72ccd5e8281155040881c6'


def read(p):
    b=p.read_bytes()
    return json.loads(b),sha256(b).hexdigest()


def run(p,reference):
    fixed,ref=read(reference/f'one-to-two-massive-donor-90-g240-{YEAR}.json')
    st,dig=read(p/f'{ROOT}-grid-static-{YEAR}.json')
    if ref!=FIXED or st!=audit():
        raise ArithmeticError('Exact fixed-node anchor and reproducible adapted static receipt required')
    out={}
    for order in 2,3:
        k=AdaptedMass(240,order);n=k.nq
        h=[]
        for steps,old in zip((8000,16000),fixed['cases'],strict=True):
            v,d=read(p/f'{ROOT}-g240-o{order}-n{steps}-{YEAR}.json')
            y=np.asarray(v['terminal_state']);a,b=v['clocks']
            if (v['steps']!=steps or v['qE_tensor_order']!=order
                or v['identity']!=st['cases'][f'G240_o{order}'] or [a['tGamma'],b['tGamma']]!=[.01,.02]
                or y.shape!=(2*n,) or not np.isfinite(y).all() or y.min()<0 or y[n:].max()>1):
                raise ArithmeticError('Adapted case identity and both finite output clocks')
            C,D,_=k.moments(y-k.seed())
            r,g,_=k.event(y)
            q1=float(np.sum(r));q2=float(np.sum(r[k.qphi<.003]))
            if (max(abs(C-b['N']),abs(D-b['N']))>2e-12 or abs(q1-b['total_N_prime'])>2e-12
                or min(g)<0 or max(z['energy_count_relative_over_gross'] for z in (a,b))>2e-8):
                raise ArithmeticError('Recomputed record does not preserve its counts or energy ledger')
            relative=b['N']/old['late_total_number']-1
            if not (abs(relative)<3e-4 and b['cold_N_q003']<a['cold_N_q003']
                and b['total_N_prime']>0>b['cold_N_prime_q003'] and q2<0
                and max(z['limited_fraction'] for z in (a,b))<1e-9):
                raise ArithmeticError('Require narrow finite-clock agreement with fixed G240 and opposite slopes')
            h.append(dict(steps=steps,raw_sha256=d,relative_to_fixed_nodes_late_number=relative,
                          late_cold_direct_event_rate=q2,clocks=v['clocks']))
        if max(abs(b[x]/a[x]-1) for a,b in zip(h[0]['clocks'],h[1]['clocks'],strict=True)
               for x in ('N','cold_N_q003'))>1e-4:
            raise ArithmeticError('Both time clocks must pass count repeatability')
        out[str(order)]=h
    drift=[abs(b['clocks'][-1]['N']/a['clocks'][-1]['N']-1)
           for a,b in zip(out['2'],out['3'],strict=True)]
    if max(drift)>1e-4:raise ArithmeticError('Adapted tensor orders disagree in late number')
    return dict(scope='Mass ratio .9, fixed bath, prescribed common width, G240; not a continuum limit.',
                fixed_nodes_reference_sha256=ref,static_sha256=dig,
                qE_order_relative_late_number_changes=drift,rows=out)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('p',type=Path);a.add_argument('--reference',type=Path)
    p=a.parse_args()
    print(json.dumps(run(p.p,p.reference or p.p),indent=2,allow_nan=False))
