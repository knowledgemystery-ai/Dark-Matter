"""Exact closed comparison times for the independent external refill experiment."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_closed_flow import atom
from one_to_two_massive_donor_live_grid240 import MassiveClosed240
from one_to_two_massive_yukawa_clocks import spin_trace


def run(steps, checkpoints):
    a=MassiveClosed240();k=a.k;n=a.n
    w=spin_trace(.9,'scalar')['width_ratio']; h=.02/steps
    y0=a.seed();y=y0.copy();rows=[];initial=0;G=0.
    ends={steps//2,steps}
    edges=k.edges
    cold=np.maximum(np.minimum(.003,edges[1:])**3-edges[:-1]**3,0)/(edges[1:]**3-edges[:-1]**3)
    identity=dict(steps=steps,width=w,source_sha256={Path(s).name:sha256(Path(s).read_bytes()).hexdigest() for s in
             (__file__,a.step.__code__.co_filename,a.__init__.__code__.co_filename)})
    checkpoints.mkdir(parents=True,exist_ok=True)
    files={j:checkpoints/f'closed-n{steps}-i{j}.json' for j in range(2000,steps+1,2000)}
    def validate(x,G):
        N,D,P,E=a.balances(x-y0)
        if max(abs(N+P),abs(D+P),abs(E))>2e-8*G or x.min()<0 or x[n:].max()>1 or not np.isfinite(x).all():
            raise ArithmeticError('At matched clocks, require both closed counts and energy')
        return N,abs(E)
    for j,p in files.items():
        if not p.exists():
            if any(f.exists() for i,f in files.items() if i>j):raise ArithmeticError('Missing immutable prefix')
            break
        u=json.loads(p.read_bytes())
        if u['identity']!=identity or u['step']!=j:raise ArithmeticError('Invalid closed control checkpoint')
        y=np.asarray(u['state']);rows=u['clocks'];G=u['gross'];initial=j
        validate(y,G)
    for i in range(initial+1,steps+1):
        u,g,l=a.step(y,h*w);v,j,m=a.step(u,h*w);y=(y+v)/2
        if max(l,m)>1e-14:raise ArithmeticError('No capacity limiter in the selected closed comparison')
        G+=.5*h*w*(g+j)
        if i in files or i in ends:
            N,E=validate(y,G)
            if i in ends:
                d,r,_=a.derivative(y)
                rows.append(dict(tGamma0=i*h,tGamma_r=i*h*w,N=N,cold_N_q003=float(cold@(y[:n]*k.phi_volume)),
                       closed_energy_absolute_defect=E,total_scalar_rate_per_reference_clock=w*float(np.dot(k.phi_volume,d[:n])),
                       direct_cold_rate_per_reference_clock=w*float(np.sum(r[k.qphi<.003]))))
            if i in files:
                atom(files[i],dict(identity=identity,step=i,gross=G,clocks=rows,state=y.tolist()))
    if [x['tGamma0'] for x in rows]!=[.01,.02]:raise ArithmeticError('Matched clocks are necessary')
    return dict(scope='Independent no-refill baseline at the exact compared external reference times.',
                identity=identity,clocks=rows,terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000));p.add_argument('checkpoints',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
