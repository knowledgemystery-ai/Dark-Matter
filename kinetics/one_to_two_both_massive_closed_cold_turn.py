"""Replay exact closed checkpoints near a change in the sign of the cold derivative."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_closed import DualMassClosed
from one_to_two_q_first_subshell_cdf_bounds import interval

DATE='2026-11-29'
BEG={8000:'09627635c55326b49b25b25f10b6697458ae70eb319d803d59cd8db64219b27e',
    16000:'bc785f8d86130385a72cf47d139fb3452b8aa5f56a553e617ad789bfbe7122d0'}
EARLY_FINE='a2fa194816faeeb50cd2f7c46d9910ca8b06f826f95e804f5857b32abf8822c7'
END={8000:'d0f981152237d994549df06df186d3f199e7ccf71a5875af60346e272ed357fe',
    16000:'09c7c707ba62646c8cda32fffac9ae43059c26ef64b3d74ab8384c1221113cc2'}


def read(p,h):
    b=p.read_bytes()
    if p.suffix=='.gz':b=gzip.decompress(b)
    if sha256(b).hexdigest()!=h:raise ArithmeticError('Exact closed pathway input')
    return json.loads(b)


def replay(n,source,target):
    s=3*n//4;h=.02/n;stride=n//400
    k=DualMassClosed(.05);q=k.k;r=q.edges
    cut=np.maximum(np.minimum(r[1:],.003)**3-r[:-1]**3,0)/(r[1:]**3-r[:-1]**3)
    if source['step']!=s or source['identity']!=target['identity'] or source['clocks']!=target['clocks'][:1]:
        raise ArithmeticError('Source and retained target must share the exact timing and admission')
    y=np.asarray(source['state'])
    out=[]
    def sample(i):
        x,f,_=k.derivative(y);w=q.phi_volume
        out.append(dict(step=i,tGamma=i*h,projected_cold_N=float(cut@(w*y[:q.nq])),
             projected_derivative=float(cut@(w*x[:q.nq])),
             direct_event_derivative=float(np.sum(f[q.qphi<.003])),
             total_scalar_derivative=float(w@x[:q.nq])))
    sample(s)
    for i in range(s+1,n+1):
        x,g,l=k.step(y,h);z,gg,ll=k.step(x,h);y=(y+z)/2
        if i%stride==0:sample(i)
    if not np.array_equal(y,np.asarray(target['state'])):
        raise ArithmeticError('Unmodified accepted path must reproduce the exact terminal state')
    cuts={}
    for key in ('projected_derivative','direct_event_derivative'):
        z=next(i for i in range(1,len(out)) if out[i-1][key]>0>out[i][key])
        cuts[key]=[out[z-1]['tGamma'],out[z]['tGamma']]
    peak=max(out,key=lambda z:z['projected_cold_N'])
    return dict(steps=n,initial_raw_sha256=BEG[n],target_raw_sha256=END[n],
                exact_endpoint_bitwise=True,brackets=cuts,sampled_maximum=peak,
                endpoint_minus_sampled_maximum=out[-1]['projected_cold_N']-peak['projected_cold_N'],samples=out)


def run(early,terminal):
    cases=[]
    for n in (8000,16000):
        p=early/f'dualclosed50-n{n}-i{3*n//4}.json.gz'
        e=terminal/f'u0.05-n{n}.json'
        if not e.exists():e=terminal/f'u.05-n{n}.json'
        cases.append(replay(n,read(p,BEG[n]),read(e,END[n])))
    k=DualMassClosed(.05).k
    s=read(early/'dualclosed50-n16000-i8000.json.gz',EARLY_FINE)
    z=read(e,END[16000])
    a,b=[list(interval(k.edges,k.phi_volume*np.asarray(v['state'][:k.nq]),.003)) for v in (s,z)]
    return dict(early_fine_sha256=EARLY_FINE,cold_q003_support_intervals_early_late=[a,b],
                support_only_difference_interval=[b[0]-a[1],b[1]-a[0]],
                scope='First sampled local sign transition on a finite closed numerical chart, not a continuum time or global maximum.',
                cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('early',type=Path);p.add_argument('terminal',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
