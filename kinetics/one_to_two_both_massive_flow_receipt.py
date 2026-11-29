"""Reduce retained two-mass trajectories against the zero-scalar-mass control."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_conservative import BothMassive,admit

PIN='b02683955fc92c3a2dad01edd9ae6a02eef8b4560d3b85f5e0cb8a432c00a32f'


def run(path,reference):
    b=reference.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Require the checked massless-scalar G240 control')
    control=json.loads(b)['rows']['2']
    out=[]
    for u in (.001,.05):
        k=BothMassive(u);n=k.nq;source=k.seed();static=admit(k); rows=[]
        for i,steps in enumerate((8000,16000)):
            b=(path/f'u{u}-n{steps}.json').read_bytes()
            a=json.loads(b);c=a['clocks'];x=np.asarray(a['terminal_state'])
            if (a['scalar_over_M']!=u or a['fermion_over_M']!=.9 or a['steps']!=steps or a['admission']!=static
                or [v['tGamma'] for v in c]!=[.01,.02] or x.shape!=(2*n,) or not np.isfinite(x).all()
                or min(x)<0 or max(x[n:])>1):
                raise ArithmeticError('Raw fixed bath identity and both finite states')
            F=k.event(x)[0];r=c[-1];N,D,E=k.moments(x-source)
            if (max(abs(N-D),abs(N-r['N']),abs(float(sum(F))-r['total_N_rate']),
                    abs(float(sum(F[k.qphi<.003]))-r['direct_cold_rate_q003']))>3e-12
                or max(c[0]['ledger_relative_over_gross'],r['ledger_relative_over_gross'])>2e-8):
                raise ArithmeticError('Independent terminal counts, cold and bulk rates')
            ratios=[v['N']/w['N'] for v,w in zip(c,control[i]['clocks'],strict=True)]
            rows.append(dict(steps=steps,raw_sha256=sha256(b).hexdigest(),clocks=c,
                   count_ratios_to_massless_scalar=ratios,
                   relative_cold_change=r['cold_N_q003']/c[0]['cold_N_q003']-1))
        drift=max(abs(v[x]/w[x]-1) for v,w in zip(rows[0]['clocks'],rows[1]['clocks'],strict=True)
                  for x in ('N','cold_N_q003'))
        if drift>1e-3:
            raise ArithmeticError('Require both count and cold count resolution')
        out.append(dict(scalar_over_M=u,time_pair_N_and_cold_max_relative_change=drift,rows=rows))
    return dict(scope='Both finite daughters at r=.9, one receiving chart and common prescribed rest width.',
                massless_scalar_reference_sha256=PIN,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
