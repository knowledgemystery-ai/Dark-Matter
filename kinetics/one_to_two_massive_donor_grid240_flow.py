"""Finite identical-clock massive donor at fixed original parent and rest width."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_event_stage import M, Trial, observe
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_massive_donor_fixed_nodes_grid240 import Grid240

STATIC='d5c6dd84b7dba0fdce781c3c414c65b416fe888a351e60f470f451dee873dd54'
STRIDE=2000


def run(ratio,steps,admission,checkpoints):
    b=admission.read_bytes()
    if sha256(b).hexdigest()!=STATIC:
        raise ArithmeticError('Use the exact approved static source')
    a=next(u for u in json.loads(b)['rows'] if u['mass_over_parent']==ratio)
    if a!=observe(ratio*M):
        raise ArithmeticError('Exact separate massive receiver admission')
    k=Grid240(ratio*M);A=FactorizedStage(k);n=k.nq;y0=k.seed();y=y0.copy()
    h=.02/steps
    identity=dict(ratio=ratio,steps=steps,h=h,stride=STRIDE,admission=STATIC,receivers=k.nq,event_sha256=k.fixed_event_sha256,
                  sources={Path(p).name:sha256(Path(p).read_bytes()).hexdigest()
                            for p in (__file__,Trial.event.__code__.co_filename,Grid240.__init__.__code__.co_filename,FactorizedStage.step.__code__.co_filename)})
    E=G=L=0.;n0=0;clocks=[]
    label=str(round(100*ratio))
    files={i:checkpoints/f'mass{label}-n{steps}-i{i}.json' for i in range(STRIDE,steps+1,STRIDE)}
    checkpoints.mkdir(parents=True,exist_ok=True)
    for i,p in files.items():
        if not p.exists():
            if any(x.exists() for j,x in files.items() if j>i):
                raise ArithmeticError('Require contiguous immutable checkpoints')
            break
        x=json.loads(p.read_bytes())
        if x['identity']!=identity or x['step']!=i:
            raise ArithmeticError('Exact mass, source and time identity')
        y=np.asarray(x['state']);E,G,L=x['energy_gross_limiter'];n0=i;clocks=x['clocks']
    for i in range(n0+1,steps+1):
        u,e,g,l=A.step(y,h);v,ee,gg,ll=A.step(u,h)
        y=(y+v)/2
        E+=.5*h*(e+ee);G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if i in files or i in (steps//2,steps):
            N,D,Q=k.moments(y-y0)
            if max(abs(N-D),abs(Q-E))>2e-8*max(N,G) or min(y)<0 or max(y[n:])>1:
                raise ArithmeticError('Actual stage count, energy and fermion capacities failed')
            if i in (steps//2,steps):
                sc=y[:n]*k.phi_volume;a,b=k.edges[:-1],k.edges[1:]
                cdf=lambda x: float(np.dot(sc,np.maximum(np.minimum(x,b)**3-a**3,0)/(b**3-a**3))/N)
                clocks.append(dict(tGamma=.01 if i==steps//2 else .02,N_generated=float(N),
                   donor_added=float(D),absolute_energy_ledger_defect=float(abs(Q-E)),cold_q001=cdf(.001),cold_q003=cdf(.003),
                   cold_q1=cdf(.1),mean_scalar_q=float(np.dot(sc,k.avg_q)/N)))
            if i in files:
                f=files[i];p=f.with_suffix('.json.tmp')
                p.write_text(json.dumps(dict(identity=identity,step=i,clocks=clocks,state=y.tolist(),
                         energy_gross_limiter=[E,G,L]),indent=2,allow_nan=False)+'\n');p.replace(f)
    if len(clocks)!=2:raise ArithmeticError('Both matched time endpoints required')
    return dict(scope='G240 receiving-only change at the exact G180 massive q/E events, fixed bath and prescribed width.',
        identity=identity,clocks=clocks,limiter_energy_fraction=L/G,terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('ratio',type=float,choices=(.9,))
    p.add_argument('steps',type=int,choices=(8000,16000));p.add_argument('admission',type=Path);p.add_argument('checkpoints',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
