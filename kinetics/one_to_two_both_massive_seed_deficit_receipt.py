"""Reduce same-temperature chemical-deficit histories against exact zero-mu references."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_seed_deficit_flow import DeficitSeedClosed,signature
from one_to_two_both_massive_seed_fugacity_threshold import Deficit

D='2026-11-29'
PIN=('086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b',
     'be6274e33188ca2b64ccd6bfd9433385ac64e88c70b51fb98a8ff020be6185b0')


def read(p,expected=None):
    b=p.read_bytes();d=sha256(b).hexdigest()
    if expected is not None and d!=expected:raise ArithmeticError('Exact prior matched-width seed comparison')
    return json.loads(b),d


def run(path,refs):
    h,_=read(refs/f'one-to-two-both-massive-fixed-flow-{D}.json',PIN[0])
    c,_=read(refs/f'one-to-two-both-massive-closed-{D}.json',PIN[1])
    h=h['cases'][1]['rows'];c=c['rows'][1]['cases']
    out=[]
    for nu in (.0028,.004):
        k=DeficitSeedClosed(nu);a=k.k;n=a.nq;cases=[]
        for mode in ('held','closed'):
            rows=[]
            for i,steps in enumerate((8000,16000)):
                z,s=read(path/f'{mode}-{str(nu).lstrip("0")}-n{steps}.json')
                st=z['identity'];u,v=z['clocks'];y=np.asarray(z['state'])
                if (st['event_sha256']!=signature(a) or (st['deficit'],st['xi'],st['mode'],st['steps'])!=(nu,.99,mode,steps)
                        or y.shape!=((2*n if mode=='held' else 2*n+216),)
                        or not np.isfinite(y).all() or y.min()<0 or y[n:].max()>1
                        or [u['tGamma'],v['tGamma']]!=[.01,.02]):
                    raise ArithmeticError('Only donor seed changes, retain exact terminal state')
                if mode=='held':
                    donor=a.seed();p,ar,_=a.moments(y-donor);r,_,_=a.event(y)
                    f=h[i]['clocks'][-1];baseN=f['N'];basecold=f['cold_N_q003']
                    bud=abs(p-ar)
                else:
                    p,ar,m,e=k.balances(y-k.seed());r,_,_=k.event(y)
                    f=c[i]['rows'][-1]['closed'];baseN=f['scalar_N'];basecold=f['cold_N_q003']
                    bud=max(abs(p+m),abs(ar+m),abs(e))
                if max(bud,abs(p-v['N']),abs(np.sum(r)-v['rates']['net']),
                       abs(np.sum(r[a.qphi<.003])-v['rates']['net_cold']))>2e-12:
                    raise ArithmeticError('Independent archived budget and rate validation')
                rows.append(dict(steps=steps,raw_sha256=s,seed=z['seed_discrete_angular_witness'],clocks=z['clocks'],
                   late_N_relative_to_99=p/baseN-1,
                   late_cold_relative_to_99=v['cold_N_q003']/basecold-1))
            drift=max(abs(b[q]/a[q]-1) for a,b in zip(rows[0]['clocks'],rows[1]['clocks'],strict=True)
                      for q in ('N','cold_N_q003'))
            if drift>1e-5:raise ArithmeticError('Require time repeatability in both counts')
            cases.append(dict(mode=mode,time_relative_count_drift=drift,rows=rows))
        out.append(dict(chemical_deficit=nu,initial_local_gain_permitted=nu>Deficit(.99,0.).local_limit,cases=cases))
    return dict(scope='Two chemical deficits at fixed temperature, width and controlled bath. No physical chemical potential inferred.',
                exact_99_references=list(PIN),seed_deficits=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('refs',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
