"""Audit the G96/G144/G216 live-mother ladder without changing G180 daughters."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed
from one_to_two_q_first_receiving_flow_receipt import rd

STATIC='7c9b07e9fa6a12ece0506a73a028b432e44184cd8aca3c721e829f8b44521405'
LIVE='148cdfe4d4ce86338812da720d138c2bd078a4b0bef7622e3700acb86d677b13'
MESH='82b7c95929c2b3e997245efef930d56391203723296d5a1fd72a6575aab3cdc7'
WORKER='8eac531fff1ffa317e7b6ba92f54fb06ebd2b2fab9bdc1c3ef3bcc8a7f9fd02f'


def run(raw,prior216,prior144,packed=False):
    A,_=rd(prior216,LIVE); B,_=rd(prior144,MESH)
    D=[r['scalar_N'] for r in A['cases'][-1]['clocks']]
    C=[r['scalar_N'] for r in B['cases'][-1]['obs']]
    k=build(2);p=Closed(k,96);u=p.seed()
    rows=[]
    for n in (8000,16000):
        x,h=rd(raw/(f'live-96-n{n}.json'+('.gz' if packed else '')))
        id=x['identity'];v=np.asarray(x['terminal_state'])
        if (id['parent_shells'],id['steps'],id['configuration'],id['static_sha256'],
            id['source_sha256']['one_to_two_q_first_live_parent_mesh_flow.py'])!=(96,n,[180,.02,2000,45598],STATIC,WORKER):
            raise ArithmeticError('Use only exact 96-shell control and parent source')
        if v.shape!=(456,) or not np.isfinite(v).all() or min(v)<0 or max(v[180:])>1:
            raise ArithmeticError('Exact physical terminal capacities required')
        s,c,a,e=p.balances(v-u);cl=x['clocks'];g=[abs(s+a),abs(c+a),abs(e)]
        if s!=cl[1]['scalar_N'] or max(g)>3e-11 or [v['tGamma'] for v in cl]!=[.01,.02]:
            raise ArithmeticError('Independent state must reclose both number invariants and total energy')
        rows.append(dict(steps=n,raw_sha256=h,clocks=cl,ledger_abs=g,gross_limiter=x['gross_energy_limiter_fraction']))
    t=[v['scalar_N'] for v in rows[-1]['clocks']]
    return dict(scope='Only parent receiver varies at fixed G180 daughters; no spatial continuum inferred.',
       exact_references=[LIVE,MESH],cases=rows,
       paired_number_ladder=[dict(clock=age,N96=a,N144=b,N216=c,relative_96_to_144_change=b/a-1,
              relative_144_to_216_change=c/b-1.) for age,a,b,c in zip((.01,.02),t,C,D,strict=True)],
       late_time_refinement=abs(rows[0]['clocks'][-1]['scalar_N']/t[-1]-1))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('raw','prior216','prior144'):p.add_argument(k,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
