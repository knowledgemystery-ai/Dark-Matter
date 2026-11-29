"""Compare two warm redistributions under identical initial global moments and cold seed."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_moment_matched_seed import MomentSeedClosed,signature,run as orbit
from one_to_two_entropy_event_trial import pair_logits

D='2026-11-29'
PIN='a0da2a48f40fd5bc7149d80e04193d1c817efa1625add95e774b39d055b8a18f'


def read(p,h=None):
    b=p.read_bytes();v=sha256(b).hexdigest()
    if h is not None and v!=h:raise ArithmeticError('Original number-matched reference')
    return json.loads(b),v


def run(path,refs):
    ref,_=read(refs/f'one-to-two-both-massive-number-matched-seed-{D}.json',PIN)
    out=[]
    exact_cold=[]
    for packet in ('wide','alternate'):
        a=MomentSeedClosed(packet);k=a.k;n=k.nq
        z,sha=read(path/f'{packet}-static.json')
        if z!=orbit(packet,'held',0,path):raise ArithmeticError('Same thermal root and two moment constraints')
        exact_cold.append(z['initial_rates']['net_cold'])
        results=[]
        for mode,prior in zip(('held','closed'),ref['cases'],strict=True):
            cases=[]
            for i,steps in enumerate((8000,16000)):
                f,d=read(path/f'{packet}-{mode}-n{steps}.json')
                id=f['identity'];u,v=f['clocks'];x=np.asarray(f['state'])
                if ((id['mode'],id['steps'])!=(mode,steps) or id['event_sha256']!=signature(k)
                    or id['fitted_seed']!=a.k.fit or not np.isfinite(x).all() or x.min()<0 or x[n:].max()>1):
                    raise ArithmeticError('Retain exact shell identities and physical capacities')
                D0,_=pair_logits(x[n:2*n],k.ic,k.wc,False)
                B,_=pair_logits(x[:n],k.ip,k.wp,True)
                if mode=='held':
                    F=k.parent_fermi;r=k.event(x)[0];N,P,_=k.moments(x-k.seed());err=abs(N-P)
                else:
                    F,_=pair_logits(x[2*n:],a.pi,a.pw,False)
                    r=a.event(x)[0];N,P,C,E=a.balances(x-a.seed());err=max(abs(N+C),abs(P+C),abs(E))
                if max(err,abs(N-v['N']),abs(sum(r)-v['rates']['net']))>2e-12 or [u['tGamma'],v['tGamma']]!=[.01,.02]:
                    raise ArithmeticError('Independently balanced terminal state and exact clocks')
                bins=(k.qphi<.003,(k.qphi>=.003)&(k.qphi<.1),k.qphi>=.1)
                split=[dict(net=float(np.sum(r[mask])),
                            induced=float(np.sum((k.rateprefactor*(F-D0)*B)[mask]))) for mask in bins]
                y=x[:n]*k.phi_volume
                earlier=prior['cases'][i]['clocks'][-1]
                cases.append(dict(steps=steps,raw_sha256=d,clocks=f['clocks'],late_source_cold_mid_warm=split,
                    archived_mean_q_T=float((k.avg_q@y)/N),ratio_to_number_only_bulk=N/earlier['N'],
                    ratio_to_number_only_cold=v['cold_N_q003']/earlier['cold_N_q003']))
            drift=max(abs(y[key]/x[key]-1) for x,y in zip(cases[0]['clocks'],cases[1]['clocks'],strict=True)
                     for key in ('N','cold_N_q003'))
            if drift>3e-5:raise ArithmeticError('Relative clock repeatability')
            results.append(dict(mode=mode,step_pair_max_count_drift=drift,cases=cases))
        out.append(dict(packet=packet,static_sha256=sha,initial=z,cases=results))
    if exact_cold[0]!=exact_cold[1]:raise ArithmeticError('Same exact cold events initially')
    return dict(scope='Matched starting number and energy with two nonthermal warm-tail interventions, not a physical seed.',
                prior_number_matched_sha256=PIN,results=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('refs',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
