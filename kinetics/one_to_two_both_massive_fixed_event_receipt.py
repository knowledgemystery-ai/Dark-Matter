"""Compare frozen G240 nodes with G360 re-integration and the original receiver."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_conservative import BothMassive,admit
from one_to_two_both_massive_fixed_events_grid360 import FrozenG360,signature
from one_to_two_both_massive_receipt_guard import validate_retained_clocks

PIN='086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b'
REGENERATED_PIN='8d554d8da55b4631c43c7503a3b1bc792e8a5066597d17127665f7a55290a90d'


def run(path,reference,regenerated):
    b=reference.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Exact three-control base G240 required')
    reraw=regenerated.read_bytes();res=[]
    if sha256(reraw).hexdigest()!=REGENERATED_PIN:
        raise ArithmeticError('Exact retained regenerated G360 receipt required')
    for u,a,r in zip((.001,.05),json.loads(b)['cases'],json.loads(reraw)['dual_mass_cases'],strict=True):
        k=FrozenG360(u); st=admit(k); tag=signature(BothMassive(u))
        if signature(k)!=tag:raise ArithmeticError('Fixed positive event table')
        h=next(a for a in r['receivers'] if a['receivers']==360)['cases']
        out=[]
        for steps,g,n in zip((8000,16000),a['rows'],h,strict=True):
            v=(path/f'u{u}-f360-n{steps}.json').read_bytes()
            x=json.loads(v);nid=x['identity'];cs=x['clocks'];y=np.asarray(x['terminal_state'])
            if (nid['source_event_sha256']!=tag or nid['receivers']!=360 or nid['source_receivers']!=240
                or x['steps']!=steps or x['admission']!=st or nid['scalar']!=u
                or [q['tGamma'] for q in cs]!=[.01,.02] or len(y)!=720 or y.min()<0 or y[360:].max()>1
                or not np.isfinite(y).all() or max(q['ledger_relative_over_gross'] for q in cs)>2e-8):
                raise ArithmeticError('Retain exact event geometry across receiving change')
            validate_retained_clocks(k,y,cs)
            R=k.event(y)[0]
            N,D,_=k.moments(y-k.seed())
            f=cs[-1]
            if max(abs(N-f['N']),abs(N-D),abs(float(sum(R))-f['total_N_rate']),
                   abs(float(sum(R[k.qphi<.003]))-f['direct_cold_rate_q003']))>3e-12:
                raise ArithmeticError('Reclosed signed rates and final counts')
            o=g['clocks'][-1];j=n['clocks'][-1]
            measures=('N','cold_N_q003','direct_cold_rate_q003')
            out.append(dict(steps=steps,raw_sha256=sha256(v).hexdigest(),clocks=cs,
                receiver_effect_relative={q:f[q]/o[q]-1 for q in measures},
                regenerated_on_same_receiver_relative={q:j[q]/f[q]-1 for q in measures}))
        dr=max(abs(b[q]/a[q]-1) for a,b in zip(out[0]['clocks'],out[1]['clocks'],strict=True)
               for q in ('N','cold_N_q003'))
        if dr>1e-3:raise ArithmeticError('Resolve both bulk and cold count in time')
        res.append(dict(scalar_over_M=u,fixed_event_vector_sha256=tag,maximum_timestep_count_drift=dr,cases=out))
    return dict(scope='Second discrete G360 experiment; event positions and weights are exactly preserved from G240.',
                original_receipt_sha256=PIN,regenerated_receipt_sha256=sha256(reraw).hexdigest(),cases=res)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path);p.add_argument('reference',type=Path);p.add_argument('regenerated',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
