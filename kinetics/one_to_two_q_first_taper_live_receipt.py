"""Cross receiver refinement with parent closure using four matched late endpoints."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_cold_refinement import adapt
from one_to_two_q_first_live_parent import Closed
from one_to_two_q_first_receiving_flow_receipt import rd

LIVE='148cdfe4d4ce86338812da720d138c2bd078a4b0bef7622e3700acb86d677b13'
TAPER='ab74dc29c55c1b656473c298f0dc788fc0016484d7f95bfaace7e195f736017b'
STATIC='e63b5123da93d4635d978b6f1463078b8542b0414b2ecf978900fc913cd6ad31'


def run(root,live,taper,packed=False):
    x,_=rd(live,LIVE);t,_=rd(taper,TAPER)
    B0=x['cases'][-1]['clocks'][-1]
    n0=B0['held_parent_N'];a0=B0['scalar_N'];n1=t['records'][-1]['generated']
    k=adapt(4,True,42);x=Closed(k,216);v=x.seed()
    cases=[]
    for s in (8000,16000):
        j,h=rd(root/(f'taper-live216-n{s}.json'+('.gz' if packed else '')))
        i=j['identity']
        if i['source_sha256'].get('one_to_two_q_first_taper_live_flow.py')!='a68c06472171d374e34f023134cf9f43410e692928fab9f1324530ec17d50b55':
            raise ArithmeticError('Use original tapered closed worker exactly')
        if (i['steps'],i['parent_shells'],i['configuration'],i['static_sha256'])!=(s,216,[285,.02,2000,127054],STATIC):
            raise ArithmeticError('Exact tested tapered parent and clocks only')
        y=np.asarray(j['terminal_state']);a,b=j['clocks']
        if y.shape!=(786,) or not np.isfinite(y).all() or min(y)<0 or max(y[k.nq:])>1 or (a['tGamma'],b['tGamma'])!=(.01,.02):
            raise ArithmeticError('Quantum capacities and two archive clocks required')
        z,f,p,E=x.balances(y-v)
        if max(abs(z+p),abs(f+p),abs(E))>2e-8*z or z!=b['scalar_N']:
            raise ArithmeticError('Independent closed budgets do not match')
        cases.append(dict(steps=s,raw_sha256=h,late_taper_closed_N=z,baseline_taper_held_N=n1,
                          baseline_uniform180_closed_N=a0,baseline_uniform180_held_N=n0,
                          closed_over_held_taper=z/n1,closed_over_held_uniform180=a0/n0,
                          taper_over_uniform_closed=z/a0,taper_over_uniform_held=n1/n0,
                          interaction_ratio=(z/n1)/(a0/n0),closed_clocks_with_ledgers=j['clocks']))
    return dict(scope='Matched two-by-two finite geometry-by-parent experiment, not continuum convergence or physical abundance.',
           receipts=[LIVE,TAPER],cases=cases,
           relative_timestep_change=abs(cases[0]['late_taper_closed_N']/cases[1]['late_taper_closed_N']-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','live','taper'):p.add_argument(name,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
