"""Controlled external relaxation of the parent with an explicit number/energy ledger."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed

STATIC='7c9b07e9fa6a12ece0506a73a028b432e44184cd8aca3c721e829f8b44521405'
STRIDE=2000
RATE=400.


def half_refill(a,r,blend,target):
    if blend==0:return r,(0.,0.)
    n=2*a.n
    s=r.copy()
    old=r[n:]
    new=old+(target-old)*blend
    if min(new)<0 or max(new)>1:
        raise ArithmeticError('Exact affine refill must preserve fermion capacities')
    s[n:]=new
    d=new-old
    return s,(float(np.dot(a.volume,d)),float(np.dot(a.en*a.volume,d)))


def step(a,y,h,blend,seed):
    u,ext1=half_refill(a,y,blend,seed)
    v,g,ll=a.step(u,h)
    p,gg,lll=a.step(v,h)
    z=(u+p)/2.
    r,ext2=half_refill(a,z,blend,seed)
    return r,np.asarray(ext1)+ext2,(g+gg)*h/2.,(ll+lll)*h/2.


def run(steps,checkpoints,static_receipt):
    if sha256(static_receipt.read_bytes()).hexdigest()!=STATIC:
        raise ArithmeticError('Admitted parent stage')
    k=build(2);A=Closed(k,216);n=k.nq;y0=A.seed();y=y0.copy()
    h=.02/steps;blend=-np.expm1(-RATE*h/2)
    n0=float(np.dot(A.volume,y0[2*n:]))
    W=np.zeros(2);G=L=0.
    sources={Path(p).name:sha256(Path(p).read_bytes()).hexdigest() for p in (Closed.step.__code__.co_filename,__file__)}
    identity=dict(nsteps=steps,rate=RATE,clocks=[.01,.02],admission=STATIC,
              parent_shells=216,source_hashes=sources,stride=STRIDE)
    def inspect(y,W):
        v,u,p,E=A.balances(y-y0)
        errs=[abs(v+p-W[0]),abs(u+p-W[0]),abs(E-W[1])]
        if max(errs)>3e-11 or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all():
            raise ArithmeticError('External ledger or occupation capacities failed')
        return v,u,p,E,errs
    checkpoints.mkdir(parents=True,exist_ok=True)
    paths={i:checkpoints/f'refill400-n{steps}-i{i}.json' for i in range(STRIDE,steps+1,STRIDE)}
    at=0;clocks=[]
    for i,p in paths.items():
        if not p.exists():
            if any(q.exists() for a,q in paths.items() if a>i):
                raise ArithmeticError('Require a contiguous immutable checkpoint prefix')
            break
        m=json.loads(p.read_bytes())
        if m['identity']!=identity or m['step']!=i:
            raise ArithmeticError('Wrong source, refill rate or temporal checkpoint')
        y=np.asarray(m['state']);W=np.asarray(m['external_number_and_energy'])
        inspect(y,W);G,L=m['gross_and_limiter'];at=i;clocks=m['observed']
    for i in range(at+1,steps+1):
        y,x,g,b=step(A,y,h,blend,y0[2*n:])
        W+=x;G+=g;L+=b
        if i in paths or i in (steps//2,steps):
            s,c,p,e,b=inspect(y,W)
            if i in (steps//2,steps):
                m=k.phi_volume*y[:n]
                clocks.append(dict(tGamma=.01 if i==steps//2 else .02,scalar_N=s,
                    parent_net_fraction=-p/n0,donor_increment=c,parent_number_change=p,
                    external_number=float(W[0]),external_energy=float(W[1]),total_energy_change=e,
                    closure_errors=b,cold_shell_mean_fraction=float(m[k.avg_q<.1].sum()/s)))
            if i in paths:
                f=paths[i];tmp=f.with_suffix('.json.tmp')
                tmp.write_text(json.dumps(dict(step=i,identity=identity,state=y.tolist(),
                    external_number_and_energy=W.tolist(),gross_and_limiter=[G,L],observed=clocks),
                    indent=2,allow_nan=False)+'\n')
                tmp.replace(f)
    if [x['tGamma'] for x in clocks]!=[.01,.02]:
        raise ArithmeticError('Both matched times must be present')
    return dict(scope='Arbitrary dimensionless exponential release/replenishment control, not a physical refill rate.',
                identity=identity,observed=clocks,relative_limiter=L/G,terminal=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('checkpoints',type=Path)
    p.add_argument('static_receipt',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
