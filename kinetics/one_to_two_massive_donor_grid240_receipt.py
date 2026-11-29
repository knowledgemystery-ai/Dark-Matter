"""Independent fixed-node spatial control of the earlier negative massive cold rate."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_event_stage import M
from one_to_two_massive_donor_fixed_nodes_grid240 import Grid240
from one_to_two_q_first_receiving_flow_receipt import rd

REF='05082329ee1e366934c50fcedc4083487166c6a3a7d31a646644e69cdf720df8'
STATIC='d5c6dd84b7dba0fdce781c3c414c65b416fe888a351e60f470f451dee873dd54'


def run(raw,reference,packed=False):
    h,_=rd(reference,REF)
    k=Grid240(.9*M);n=k.nq;v0=k.seed()
    cases=[]
    for a in h['cases']:
        s=a['steps'];x,d=rd(raw/(f'grid240-mass90-n{s}.json'+('.gz' if packed else '')))
        i=x['identity'];v=np.asarray(x['terminal_state'])
        if (i['ratio'],i['steps'],i['receivers'],i['admission'],i['event_sha256'])!=(.9,s,240,STATIC,k.fixed_event_sha256):
            raise ArithmeticError('Must preserve the exact G180 event node arrays')
        if v.shape!=(2*n,) or not np.isfinite(v).all() or min(v)<0 or max(v[n:])>1:
            raise ArithmeticError('Archived occupations corrupt')
        z,c,E=k.moments(v-v0);q,b=x['clocks']
        if z!=b['N_generated'] or max(abs(z-c),b['absolute_energy_ledger_defect'])>2e-8*z or [q['tGamma'],b['tGamma']]!=[.01,.02]:
            raise ArithmeticError('Negative diagnostic requires the correct underlying finite ledger')
        r,g,block=k.event(v);massflux=k.expand(r)[:n]*k.phi_volume
        if block.any() or abs(massflux.sum()-r.sum())>4e-15*g.sum():
            raise ArithmeticError('Independent projected number slopes must close')
        lo,hi=k.edges[:-1],k.edges[1:];cut=.003
        f=np.maximum(np.minimum(hi,cut)**3-lo**3,0)/(hi**3-lo**3)
        vals=[float(np.dot(f,massflux)),float(r[k.qphi<cut].sum())]
        cases.append(dict(steps=s,raw_sha256=d,exact_event_sha256=k.fixed_event_sha256,
                       late_cold_rates_projected_and_direct=vals,
                       late_total_number=z,late_total_slope=float(r.sum()),
                       relative_change_to_G180=z/a['comparison'][-1]['N_generated']-1.,
                       relative_cold_number_change=b['cold_q003']*z/(q['cold_q003']*q['N_generated'])-1.))
    return dict(scope='Exact G180 event nodes with G240 receiving, only two finite clocks. No continuum or physical claim.',
                exact_G180_reference=REF,cases=cases,
                temporal_late_change=abs(cases[0]['late_total_number']/cases[1]['late_total_number']-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('raw',type=Path);p.add_argument('reference',type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
