"""Reduce the three clock interventions with signed late rates and external ledgers."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_external_refill_clock import EXT
from one_to_two_massive_donor_live_grid240 import MassiveClosed240,admit
from one_to_two_massive_yukawa_clocks import spin_trace

MODES=('closed','co-scaled','fixed')


def run(path):
    a=MassiveClosed240();k=a.k;n=a.n
    width=spin_trace(.9,'scalar')['width_ratio']; st=admit(a)
    out=[]
    for steps in (8000,16000):
        z={}
        for mode in MODES:
            b=(path/f'{mode}-n{steps}.json').read_bytes()
            raw=json.loads(b);ys=np.asarray(raw['terminal_state'])
            identity=raw['identity'];clocks=raw['clocks']
            if (identity['steps']!=steps or identity['width']!=width or len(ys)!=2*n+len(a.en)
                or not np.isfinite(ys).all() or ys.min()<0 or ys[n:].max()>1
                or [x['tGamma0'] for x in clocks]!=[.01,.02]
                or any(abs(x['tGamma0']*width-x['tGamma_r'])>1e-16 for x in clocks)):
                raise ArithmeticError('Both shared control clocks and admissible exact state')
            if mode!='closed' and (identity['mode']!=mode or identity['admission']!=st or
                     identity['external_rate_per_reference_width']!=(EXT if mode=='fixed' else EXT*width)):
                raise ArithmeticError('The two refill conventions must differ in exactly the refill clock')
            N,D,P,E=a.balances(ys-a.seed());d,r,_=a.derivative(ys)
            l=clocks[-1]
            error=max(abs(N+P-l.get('external_number',0.)),abs(D+P-l.get('external_number',0.)),
                      abs(E-l.get('external_energy',0.)),abs(N-l['N']),
                      abs(width*np.dot(k.phi_volume,d[:n])-l['total_scalar_rate_per_reference_clock']),
                      abs(width*np.sum(r[k.qphi<.003])-l['direct_cold_rate_per_reference_clock']))
            if error>3e-11:
                raise ArithmeticError('Independent exact terminal budget and signed rates')
            z[mode]=dict(raw_sha256=sha256(b).hexdigest(),clocks=clocks)
        comparison=[]
        for u,v,w in zip(*(z[m]['clocks'] for m in MODES),strict=True):
            comparison.append(dict(tGamma0=u['tGamma0'],
                fixed_over_scaled=w['N']/v['N'],fixed_over_closed=w['N']/u['N'],
                late_or_early_signed_cold_rates=[i['direct_cold_rate_per_reference_clock'] for i in (u,v,w)],
                cold_number_by_mode=[i['cold_N_q003'] for i in (u,v,w)]))
        out.append(dict(steps=steps,cases=z,comparison=comparison))
    e=max(abs(v['N']/u['N']-1) for m in MODES for u,v in zip(out[0]['cases'][m]['clocks'],
                                                           out[1]['cases'][m]['clocks'],strict=True))
    if e>1e-3:raise ArithmeticError('Clock refinement is insufficient for the count comparison')
    return dict(scope='Prescribed vacuum width and separately clocked toy relaxation, not a physical rate or cosmology.',
                modes=list(MODES),max_relative_count_change_on_halving_step=e,results=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
