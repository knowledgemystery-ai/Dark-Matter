"""Check parent receiver refinement or arbitrary numerical replenishment separately."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed
from one_to_two_q_first_receiving_flow_receipt import rd

LIVE='148cdfe4d4ce86338812da720d138c2bd078a4b0bef7622e3700acb86d677b13'
STATIC='7c9b07e9fa6a12ece0506a73a028b432e44184cd8aca3c721e829f8b44521405'


def run(kind,root,reference,packed=False):
    prior,_=rd(reference,LIVE)
    r=prior['cases'][-1]['clocks']
    k=build(2);n=k.nq
    refill=kind=='refill'
    m=216 if refill else 144
    a=Closed(k,m);u=a.seed()
    rows=[]
    for s in (8000,16000):
        stem=f'refill400-n{s}.json' if refill else f'live-144-n{s}.json'
        j,h=rd(root/(stem+('.gz' if packed else '')))
        info=j['identity']
        if refill:
            if info['source_hashes'].get('one_to_two_q_first_parent_refill.py')!='8d0adb71ddccfc187361e04cb9c35f865899da87e50906be3b28ea0b38707d21':
                raise ArithmeticError('Original running refill worker must match exactly')
            tag=(info['nsteps'],info['clocks'],info['admission'],info['parent_shells'],info['rate'])
            if tag!=(s,[.01,.02],STATIC,m,400.):
                raise ArithmeticError('Exact blinded numerical parent refill schedules only')
            y=np.asarray(j['terminal']);clocks=j['observed'];lim=j['relative_limiter']
            ext=[clocks[-1]['external_number'],clocks[-1]['external_energy']]
        else:
            if info['source_sha256'].get('one_to_two_q_first_live_parent_mesh_flow.py')!='8eac531fff1ffa317e7b6ba92f54fb06ebd2b2fab9bdc1c3ef3bcc8a7f9fd02f':
                raise ArithmeticError('Original running mesh worker must match exactly')
            tag=(info['steps'],info['configuration'],info['static_sha256'],info['parent_shells'])
            if tag!=(s,[180,.02,2000,45598],STATIC,m):
                raise ArithmeticError('Exact closed parent chart only')
            y=np.asarray(j['terminal_state']);clocks=j['clocks'];lim=j['gross_energy_limiter_fraction']
            ext=[0.,0.]
        if [x['tGamma'] for x in clocks]!=[.01,.02] or y.shape!=(2*n+m,) or not np.isfinite(y).all() or min(y)<0 or max(y[n:])>1:
            raise ArithmeticError('Matched clocks and physical closure required')
        p,c,q,E=a.balances(y-u)
        ledger=[abs(p+q-ext[0]),abs(c+q-ext[0]),abs(E-ext[1])]
        if max(ledger)>3e-11 or p!=clocks[-1]['scalar_N']:
            raise ArithmeticError('Independent three-species external/closed ledgers must reclose')
        observations=[]
        for v,x in zip(r,clocks,strict=True):
            yN=x['scalar_N']
            obs=dict(clock=x['tGamma'],scalar_N=yN,live216_reference_N=v['scalar_N'],
                   held_reference_N=v['held_parent_N'],relative_difference_from_closed_216=yN/v['scalar_N']-1.)
            if refill:
                obs.update(external_parent_number=x['external_number'],external_parent_energy=x['external_energy'],
                    fraction_of_closed_to_held_gap_recovered=(yN-v['scalar_N'])/(v['held_parent_N']-v['scalar_N']))
            observations.append(obs)
        rows.append(dict(steps=s,raw_sha256=h,obs=observations,
                         terminal_absolute_budget_errors=ledger,gross_energy_limiter_fraction=lim))
    x,y=[r0['obs'][-1]['scalar_N'] for r0 in rows]
    return dict(scope='Numerical parent-only perturbation, same unresolved G180 daughters, no physical rate or prediction.',
                kind=kind,parent_shells=m,exact_live216_reference=LIVE,cases=rows,late_timestep_change=abs(x/y-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kind',choices=('mesh','refill'));p.add_argument('root',type=Path);p.add_argument('reference',type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
