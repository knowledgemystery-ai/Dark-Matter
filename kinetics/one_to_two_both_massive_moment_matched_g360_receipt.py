"""Verify a separate receiver and event rule for both moment-matched warm seeds."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_moment_matched_g360 import MomentSeedG360,signature

PIN='fe27069f333b41cbed6b7729209bc8c38174f2c76c7aca3cf1b532ef9572257d'


def run(path,old):
    q=old.read_bytes()
    if sha256(q).hexdigest()!=PIN:raise ArithmeticError('Exact both-moment G240 reference')
    data=[]
    for label,a in zip(('wide','alternate'),json.loads(q)['results'],strict=True):
        k=MomentSeedG360(label);n=k.nq;cs=[]
        for steps,b in zip((8000,16000),a['cases'][0]['cases'],strict=True):
            f=(path/f'{label}-n{steps}.json').read_bytes();p=json.loads(f);z=p['identity']
            y=np.asarray(p['state']);S,D,E=k.moments(y-k.seed());v=p['clocks'][-1]
            r=k.event(y)[0]
            if ((z['packet'],z['steps'],z['grid'])!=(label,steps,360) or z['fit']!=k.fit
                or z['event_sha256']!=signature(k) or y.shape!=(2*n,) or y.min()<0
                or y[n:].max()>1 or not np.isfinite(y).all()
                or max(abs(S-D),abs(S-v['N']),abs(float(sum(r[k.qphi<.003]))-v['direct_cold_rate']))>2e-12):
                raise ArithmeticError('Retain exact mesh states, capacities, paired counts and signed cut')
            if [a['tGamma'] for a in p['clocks']]!=[.01,.02]:
                raise ArithmeticError('Keep both reference time coordinates')
            r0=b['clocks'][-1]
            cs.append(dict(steps=steps,raw_sha256=sha256(f).hexdigest(),clocks=p['clocks'],
                           relative_late_N_to_G240=S/r0['N']-1,
                           relative_late_cold_to_G240=v['cold_N_q003']/r0['cold_N_q003']-1))
        drift=max(abs(b[z]/a[z]-1) for a,b in zip(cs[0]['clocks'],cs[1]['clocks'],strict=True)
                  for z in ('N','cold_N_q003'))
        if drift>2e-5:raise ArithmeticError('Test temporal sensitivity separately')
        data.append(dict(packet=label,time_paired_count_drift=drift,cases=cs))
    a,b=(p['cases'][-1]['clocks'][-1] for p in data)
    return dict(scope='Two exact moment-matched seed constructions on a regenerated G360 held chart only.',
                exact_G240_reference_sha256=PIN,late_bulk_ratio_wide_to_alternate=a['N']/b['N'],
                late_cold_ratio_wide_to_alternate=a['cold_N_q003']/b['cold_N_q003'],results=data)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path);p.add_argument('old',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
