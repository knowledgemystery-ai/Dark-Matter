"""Verify moment-preserving cold-local deficits against unmodified and uniform seeds."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_local_deficit_moments import LocalDeficitClosed,signature,run as orbit

D='2026-11-29'
PINS=('086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b',
      'be6274e33188ca2b64ccd6bfd9433385ac64e88c70b51fb98a8ff020be6185b0',
      '3662f225d4b33173de026f8068b86d49ad491a4b42822a2c6ab8191dd359784f')


def read(path,expected=None):
    b=path.read_bytes();h=sha256(b).hexdigest()
    if expected is not None and h!=expected:raise ArithmeticError('Use exact matched benchmark')
    return json.loads(b),h


def run(path,reference):
    h=read(reference/f'one-to-two-both-massive-fixed-flow-{D}.json',PINS[0])[0]['cases'][1]['rows']
    c=read(reference/f'one-to-two-both-massive-closed-{D}.json',PINS[1])[0]['rows'][1]['cases']
    d=read(reference/f'one-to-two-both-massive-seed-deficit-flow-{D}.json',PINS[2])[0]['seed_deficits']
    rows=[]
    for packet,global_def in zip(('subcritical','supercritical'),d,strict=True):
        a=LocalDeficitClosed(packet);k=a.k;n=k.nq;cut=k.qphi<.003
        init,sha=read(path/f'{packet}-static.json')
        if init!=orbit(packet,'held',0,path):raise ArithmeticError('Same two-moment constrained initial witness')
        if init['seed']['local_deficit']!=global_def['chemical_deficit']:
            raise ArithmeticError('The intended exact cold deficit must match the uniform reference')
        modes=[]
        for mode,hist in zip(('held','closed'),global_def['cases'],strict=True):
            cases=[]
            for j,steps in enumerate((8000,16000)):
                r,x=read(path/f'{packet}-{mode}-n{steps}.json');id=r['identity'];y=np.asarray(r['state'])
                if ((id['mode'],id['steps'])!=(mode,steps) or id['event_sha256']!=signature(k)
                    or id['fitted_seed']!=init['seed'] or [q['tGamma'] for q in r['clocks']]!=[.01,.02]
                    or not np.isfinite(y).all() or y.min()<0 or y[n:].max()>1):
                    raise ArithmeticError('Preserve exact constrained seed and event array')
                if mode=='held':
                    N,C,_=k.moments(y-k.seed());err=abs(N-C);rates=k.event(y)[0]
                    base=h[j]['clocks'][-1];N0=base['N'];cold0=base['direct_cold_rate_q003']
                else:
                    N,C,P,E=a.balances(y-a.seed());err=max(abs(N+P),abs(C+P),abs(E));rates=a.event(y)[0]
                    base=c[j]['rows'][-1]['closed'];N0=base['scalar_N'];cold0=base['direct_cold_rate_q003']
                v=r['clocks'][-1];s=hist['rows'][j]
                if (max(err,abs(N-v['N']),abs(sum(rates[cut])-v['rates']['net_cold']))>3e-12
                    or abs(s['seed']['net_cold']-init['initial_rates']['net_cold'])>3e-16
                    or s['seed']['cold_positive_event_count']!=init['initial_rates']['cold_positive_event_count']):
                    raise ArithmeticError('Same initial cold events and independent endpoint ledgers')
                cases.append(dict(steps=steps,raw_sha256=x,clocks=r['clocks'],compare_zero_deficit_like_bath=dict(
                    bulk_relative=N/N0-1,cold_relative=v['cold_N_q003']/base['cold_N_q003']-1,cold_base_rate=cold0),
                    relative_to_uniform_deficit_bulk=N/s['clocks'][-1]['N']-1,
                    relative_to_uniform_deficit_cold=v['cold_N_q003']/s['clocks'][-1]['cold_N_q003']-1))
            drift=max(abs(b[q]/a[q]-1) for a,b in zip(cases[0]['clocks'],cases[1]['clocks'],strict=True)
                      for q in ('N','cold_N_q003'))
            if drift>3e-6:raise ArithmeticError('Time refinement of bulk and narrow cold count')
            modes.append(dict(mode=mode,max_count_time_drift=drift,cases=cases))
        rows.append(dict(packet=packet,static_sha256=sha,initial=init,cases=modes))
    return dict(scope='Localized cold deficit with both initial moments matched, experimental warm compensation only.',
                reference_sha256=list(PINS),cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
