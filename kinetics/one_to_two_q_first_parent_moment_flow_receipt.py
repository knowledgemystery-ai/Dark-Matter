"""Compare finite N/E-preserving parent shape relaxation to the exact closed control."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_parent_moment_flow import Project, entropy
from one_to_two_q_first_live_parent import Closed
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import rd

LIVE='148cdfe4d4ce86338812da720d138c2bd078a4b0bef7622e3700acb86d677b13'
STATIC='7c9b07e9fa6a12ece0506a73a028b432e44184cd8aca3c721e829f8b44521405'
WORKER='b4e7840bf308a5b755bf831cc0c8430faf6080098c0490d0e87d19cf76a39f4b'


def run(path,closed,packed=False):
    orig,_=rd(closed,LIVE);prior=orig['cases'][-1]['clocks']
    k=build(2);A=Closed(k,216);P=Project(A);ini=A.seed()
    cases=[]
    for n in (8000,16000):
        a,d=rd(path/(f'moments216-n{n}.json'+('.gz' if packed else '')))
        v=np.asarray(a['state']);meta=a['identity']
        if (meta['steps'],meta['step_width'],meta['parent_shells'],meta['stride'],meta['static'],meta['sha256']['one_to_two_q_first_parent_moment_flow.py'])!=(n,.02/n,216,2000,STATIC,WORKER):
            raise ArithmeticError('Require exact approved temporal pair and projection source')
        if v.shape!=(576,) or min(v)<0 or max(v[180:])>1 or not np.isfinite(v).all():
            raise ArithmeticError('Original endpoint must be finite and physical')
        s,f,m,e=A.balances(v-ini);x,w=a['clocks']
        r=[abs(s+m),abs(f+m),abs(e)]
        if (x['tGamma'],w['tGamma'])!=(.01,.02) or max(r)>3e-11 or s!=w['N_scalar']:
            raise ArithmeticError('Independently recomputed closed moments and endpoint must match')
        p=v[360:];tmp=P.parent(p)
        err=float(np.max(abs(tmp-p)))
        if err>2e-14 or abs((entropy(A,v)-entropy(A,ini))-w['entropy_gain'])>2e-13:
            raise ArithmeticError('Projection should be terminally idempotent and closed entropy reclose')
        rows=[dict(**r,exact_closed_N=j['scalar_N'],exact_held_N=j['held_parent_N'],
                   moment_projected_over_closed=r['N_scalar']/j['scalar_N'],
                   recovered_fraction_of_closed_to_held=(r['N_scalar']-j['scalar_N'])/(j['held_parent_N']-j['scalar_N']))
              for r,j in zip((x,w),prior,strict=True)]
        cases.append(dict(steps=n,raw_sha256=d,clocks=rows,absolute_closed_ledger_error=r,
                          terminal_projection_idempotence=err,gross_limiter_fraction=a['limiter']))
    first,last=(a['clocks'][-1]['N_scalar'] for a in cases)
    return dict(scope='Number/energy-neutral parent shape projection limit, not a physical scattering rate.',
                closed_receipt=LIVE,cases=cases,relative_late_timestep_change=abs(first/last-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path);p.add_argument('closed',type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
