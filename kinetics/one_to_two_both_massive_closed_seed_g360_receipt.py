"""Check both moment-preserving seed families on a regenerated G360 closed chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_closed_seed_g360 import G360ClosedSeeds,admit,signature

D='2026-11-29'
PINS={
 'moment-matched':'fe27069f333b41cbed6b7729209bc8c38174f2c76c7aca3cf1b532ef9572257d',
 'local-deficit-moments':'00ae87da1de1fc9b9229882d05cec68db9446a3815b314f5d779ea7e99e0f248',
 'closed-g360':'da2b8e3e897668b1acb84f6f811f87e9215e18c1cd1f309dbb2732abeac8c0d7',
 'moment-matched-g360':'19844822a8b48f223711558a0748fc3440a5fda4f908d57d5e30c1d116a80a8c'}


def read(p,expected=None):
    b=p.read_bytes();h=sha256(b).hexdigest()
    if expected is not None and h!=expected:raise ArithmeticError('Use the exact prior closed or held contrast')
    return json.loads(b),h


def run(path,reference):
    a={name:read(reference/f'one-to-two-both-massive-{name}-{D}.json',pin)[0]
       for name,pin in PINS.items()}
    base=a['closed-g360']['cases'][1]['rows']
    sub=a['local-deficit-moments']['cases']
    warm=a['moment-matched']['results']
    held=a['moment-matched-g360']['results']
    all_rows=[]
    for i,label in enumerate(('wide','alternate','subcritical','supercritical')):
        k=G360ClosedSeeds(label);c=k.k;n=c.nq;fit=c.fit
        if abs(fit['final_N']-fit['old_N'])>3e-14 or abs(fit['final_energy']-fit['old_energy'])>3e-14:
            raise ArithmeticError('Exact initial global moments')
        seed=k.seed();v=c.phi_volume;edges=c.edges
        cut=np.maximum(np.minimum(.003,edges[1:])**3-edges[:-1]**3,0)/np.diff(edges**3)
        result=[]
        for j,steps in enumerate((8000,16000)):
            z,h=read(path/f'{label}-n{steps}.json');id=z['identity'];b=z['clocks'];y=np.asarray(z['state'])
            if ((id['mode'],id['steps'],id['closed_parent_shells'],id['receivers'])!=(label,steps,216,360)
                or id['seed_fit']!=fit or id['event_sha256']!=signature(c) or id['admission']!=admit(k)
                or not np.isfinite(y).all() or y.min()<0 or y[n:].max()>1
                or [x['tGamma'] for x in b]!=[.01,.02]):
                raise ArithmeticError('Pin exact seed prescription and observational times on the new chart')
            N,C,P,E=k.balances(y-seed);d,r,_=k.derivative(y);l=b[-1]
            if (max(abs(N+P),abs(C+P),abs(E),abs(N-l['scalar_N']),abs(float(cut@(v*y[:n]))-l['cold_N_q003']),
               abs(float(sum(r[c.qphi<.003]))-l['direct_cold_rate_q003']))>2e-12
               or not 0<b[0]['entropy_increase']<l['entropy_increase']):
                raise ArithmeticError('Both conserved counts, true closed energy and signed cold moment')
            if i<2:
                old=warm[i]['cases'][1]['cases'][j]['clocks'][-1]
                regular=held[i]['cases'][j]['clocks'][-1]
                rel_held=[float(N/regular['N']),l['cold_N_q003']/regular['cold_N_q003']]
            else:
                old=sub[i-2]['cases'][1]['cases'][j]['clocks'][-1]
                rel_held=None
            result.append(dict(steps=steps,raw_terminal_sha256=h,clocks=b,
                      direct_cold_rate_no_perturbation_360=base[j]['late_projected_direct_total_rates'][1],
                      relative_G360_to_G240_closed_bulk=N/old['N']-1,
                      relative_G360_to_G240_closed_cold=l['cold_N_q003']/old['cold_N_q003']-1,
                      relative_same_seed_G360_closed_to_held_bulk_cold=rel_held))
        e=max(abs(v[w]/u[w]-1) for u,v in zip(result[0]['clocks'],result[1]['clocks'],strict=True)
              for w in ('scalar_N','cold_N_q003'))
        if e>2e-5:raise ArithmeticError('Retain timestep validation separately from grid changes')
        all_rows.append(dict(seed=label,initial=fit,time_relative_count_drift=e,rows=result))
    x,y=[c['rows'][-1]['clocks'][-1] for c in all_rows[:2]]
    return dict(scope='G360 regenerated, dynamically closed 216-shell mother, same seed construction; not a continuum limit.',
                reference_sha256=PINS,wide_to_alternate_closed_G360_bulk=x['scalar_N']/y['scalar_N'],cases=all_rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
