"""Exact fractional width-clock replay for finite scalar mass at fixed fermion mass."""
import argparse
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from one_to_two_both_massive_conservative import BothMassive
from one_to_two_both_massive_closed import DualMassClosed
from one_to_two_factorized_capacity_stage import FactorizedStage

D='2026-11-29'
START={
 ('held',8000):'02b9c391b8daca61efede1108e8fc10342f546e26c44a98dc6243795d76f9b56',
 ('held',16000):'fc9f5cb6cc02939e4c8f562c1443e413599580fa595c75998f0582f2937c3e0f',
 ('closed',8000):'cf19ee6c4006b3aba7fb07106aa1b3c84cf53dff1038feb0d15e90aaf40e926c',
 ('closed',16000):'624f3237b4135dfbd02e1cba99a9583e995fdffdb1aaf925ac0d06278aea5b29',
}
END_CLOSED={8000:'d0f981152237d994549df06df186d3f199e7ccf71a5875af60346e272ed357fe',
            16000:'09c7c707ba62646c8cda32fffac9ae43059c26ef64b3d74ab8384c1221113cc2'}
HELD='086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b'
REF_CLOSED='84e2754ec4e5c0510036429622f6abcd19342f61b707d3eddd1c496e8b4c36a6'
REF_HELD='b02683955fc92c3a2dad01edd9ae6a02eef8b4560d3b85f5e0cb8a432c00a32f'


def width(u,sgn,r=.9):
    if not 0<=u<1-r or sgn not in (-1,1):raise ValueError('One open vacuum channel')
    p=math.sqrt((1-r-u)*(1-r+u)*(1+r-u)*(1+r+u))/((1-r)*(1+r))
    spin=((1+sgn*r-u)*(1+sgn*r+u))/(1+sgn*r)**2
    return p*spin


def read(f,sha):
    a=f.read_bytes()
    if f.suffix=='.gz':a=gzip.decompress(a)
    if sha256(a).hexdigest()!=sha:raise ArithmeticError('Exact original inputs')
    return json.loads(a)


def run(mode,steps,reference,starts,closed):
    tag=steps//8000-1
    sr=(mode,steps); p=read(starts/f'{mode}-n{steps}.json.gz',START[sr])
    if mode=='held':
        pub=read(reference/f'one-to-two-both-massive-fixed-flow-{D}.json',HELD)
        sha=pub['cases'][1]['rows'][tag]['raw_sha256']
        target=read(reference/f'both-massive-fixed-flow-{D}/u0.05-n{steps}.json',sha)
        final=target['terminal_state']
        k=BothMassive(.05);op=FactorizedStage(k)
        ref=read(reference/f'one-to-two-massive-donor-adapted-grid-{D}.json',REF_HELD)
        base=[a['N'] for a in ref['rows']['2'][tag]['clocks']]
        def step(x,h):
            u,*_=op.step(x,h);v,*_=op.step(u,h);return (x+v)/2
        def rates(y):
            z,_,_=k.event(y);return np.sum(z),np.sum(z[k.qphi<.003])
    else:
        sha=END_CLOSED[steps];f=closed/f'u0.05-n{steps}.json'
        if not f.exists():f=closed/f'u.05-n{steps}.json'
        target=read(f,sha);final=target['state'];op=DualMassClosed(.05);k=op.k
        ref=read(reference/f'one-to-two-massive-donor-closed-g240-{D}.json',REF_CLOSED)
        base=[a['N_closed_240'] for a in ref['cases'][tag]['clocks']]
        def step(x,h):
            u,*_=op.step(x,h);v,*_=op.step(u,h);return (x+v)/2
        def rates(y):
            _,z,_=op.derivative(y);return np.sum(z),np.sum(z[k.qphi<.003])
    if p['step']!=steps//4 or p['identity']!=target['identity'] or p['clocks']:
        raise ArithmeticError('Archive checkpoint identity')
    h=.02/steps;y=np.asarray(p['state']);out={}
    w={s:width(.05,s) for s in (1,-1)}
    target_clock={(s,i):r*w[s] for s in w for i,r in enumerate((.01,.02))}
    n=k.nq;a,b=k.edges[:-1],k.edges[1:]
    cut=np.maximum(np.minimum(b,.003)**3-a**3,0)/(b**3-a**3)
    for j in range(steps//4,steps):
        for key,t in target_clock.items():
            if key not in out and t<=(j+1)*h:
                f=t-j*h
                if not 0<f<=h*(1+1e-10):raise ArithmeticError('Matched partial clock')
                z=step(y,f);N=float(k.phi_volume@z[:n]);v,r=rates(z)
                out[key]=dict(t_reference=(.01,.02)[key[1]],t_actual=t,partial_step=f,
                    N=N,ratio_than_zero_scalar_same_coupling=N/base[key[1]],
                    cold_N_q003=float(cut@(k.phi_volume*z[:n])),
                    N_rate_per_own_width=float(v),cold_rate_per_own_width=float(r))
        y=step(y,h)
    if set(out)!=set(target_clock) or not np.array_equal(y,np.asarray(final)):
        raise ArithmeticError('Must reproduce exact terminal from unbranched path')
    return dict(mode=mode,steps=steps,scope='Relative width at *fixed* r=.9 versus massless scalar in same illustrative channel.',
                exact_checkpoint_sha256=START[sr],exact_terminal_sha256=sha,exact_terminal_bitwise=True,
                cases=[dict(coupling='scalar' if s==1 else 'pseudoscalar',width_ratio=w[s],
                            clocks=[out[s,i] for i in range(2)]) for s in w])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=('held','closed'))
    p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('reference',type=Path);p.add_argument('starts',type=Path);p.add_argument('closed',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
