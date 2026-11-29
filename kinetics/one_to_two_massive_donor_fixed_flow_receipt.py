"""Audit exactly admitted massive-donor finite-clock traces against massless reference."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_event_stage import M, Trial
from one_to_two_q_first_receiving_flow_receipt import rd

STATIC='d5c6dd84b7dba0fdce781c3c414c65b416fe888a351e60f470f451dee873dd54'
EARLY='f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82'
LATE='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'
WORKER='e1fe093fff260d3571b49b6be529185e9addc315cb41a03f1045d2b5af0910e2'


def run(ratio,raw,early,late,packed=False):
    a,_=rd(early,EARLY);b,_=rd(late,LATE)
    control={.01:a['comparisons'][1]['clocks'][-1]['generated'],.02:b['results'][0]['records'][-1]['n_generated']}
    k=Trial(ratio*M);init=k.seed();rows=[];n=k.nq
    for steps in (8000,16000):
        stem=f'mass{round(100*ratio)}-n{steps}.json'+('.gz' if packed else '')
        x,h=rd(raw/stem);iden=x['identity'];y=np.asarray(x['terminal_state'])
        if (iden['ratio'],iden['steps'],iden['h'],iden['stride'],iden['admission'],iden['sources']['one_to_two_massive_donor_fixed_flow.py'])!=(ratio,steps,.02/steps,2000,STATIC,WORKER):
            raise ArithmeticError('Use only matched accepted mass, time and method')
        if y.shape!=(2*n,) or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all():
            raise ArithmeticError('Invalid scalar positivity or finite Fermi capacities')
        inc,c,energy=k.moments(y-init);a,b=x['clocks']
        if ([a['tGamma'],b['tGamma']]!=[.01,.02] or abs(inc/c-1)>2e-8 or inc!=b['N_generated']
             or max(v['absolute_energy_ledger_defect'] for v in (a,b))>2e-8*abs(energy)):
            raise ArithmeticError('Independent count/energy checks do not match finite receipt')
        v=[dict(**w,massless_same_clock_N=control[w['tGamma']],massive_over_massless=w['N_generated']/control[w['tGamma']]) for w in (a,b)]
        rows.append(dict(steps=steps,raw_sha256=h,comparison=v,limiter_fraction=x['limiter_energy_fraction'],
                         terminal_donor_energy_increment=float(np.dot((y-init)[n:],k.chi_volume*k.chi_energy))))
    q,r=[v['comparison'][-1]['N_generated'] for v in rows]
    return dict(scope='Fixed original parent and same prescribed rest width, comparing a separately massive FD seed and kinematics at fixed xi. No physical width, convergence or cosmology.',
                mass_ratio=ratio,exact_massless_receipts=[EARLY,LATE],static_sha256=STATIC,cases=rows,late_relative_time_refinement=abs(q/r-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('ratio',type=float,choices=(.5,.9))
    for k in ('raw','early','late'):p.add_argument(k,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
