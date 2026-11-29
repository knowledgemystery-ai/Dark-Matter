"""Finite control with instantaneous N/E-preserving parent shape redistribution."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit, xlogy

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed, deposit

STATIC='7c9b07e9fa6a12ece0506a73a028b432e44184cd8aca3c721e829f8b44521405'
STRIDE=2000


class Project:
    def __init__(self,a):
        self.n=a.n
        self.active=deposit(a.ps,np.ones_like(a.k.parentE))>0.
        self.e=a.en[self.active]
        v=a.volume[self.active]
        self.weights=np.vstack([v,v*self.e])

    def parent(self,p):
        v=p[self.active]
        t=self.weights@v
        z=np.array([0.,1.])
        for i in range(8):
            f=expit(z[0]-z[1]*self.e)
            e=self.weights@f-t
            if np.max(abs(e)/t)<5e-15:
                if z[1]<=0:
                    raise ArithmeticError('The exact fitted parent must have positive temperature')
                ans=p.copy();ans[self.active]=f
                return ans
            w=f*(1-f)
            M=self.weights@np.column_stack([w,-self.e*w])
            z-=np.linalg.solve(M,e)
        raise ArithmeticError('Parent thermalization control lost its exact number and energy invariants')

    def on(self,y):
        c=y.copy()
        c[2*self.n:]=self.parent(y[2*self.n:])
        return c


def entropy(a,y):
    n=a.n;p,f,m=np.split(y,[n,2*n]);k=a.k
    inv=np.zeros_like(p);np.divide(1.,p,out=inv,where=p>1e-300)
    S=np.log1p(p)+p*np.log1p(inv)
    def F(x):return -xlogy(x,x)-xlogy(1-x,1-x)
    return float(np.dot(k.phi_volume,S)+np.dot(k.chi_volume,F(f))+np.dot(a.volume,F(m)))


def run(steps,static,checkpoints):
    if sha256(static.read_bytes()).hexdigest()!=STATIC:
        raise ArithmeticError('Use exact published parent admission')
    k=build(2);a=Closed(k,216);n=a.n;T=Project(a)
    y0=a.seed();y=y0.copy();h=.02/steps
    if not np.array_equal(T.on(y),y):
        raise ArithmeticError('Initial parent is exactly thermal already')
    identity=dict(static=STATIC,parent_shells=216,steps=steps,step_width=h,stride=STRIDE,
         sha256={Path(p).name:sha256(Path(p).read_bytes()).hexdigest() for p in (__file__,Closed.step.__code__.co_filename)})
    checkpoints.mkdir(parents=True,exist_ok=True)
    files={i:checkpoints/f'moments216-n{steps}-i{i}.json' for i in range(STRIDE,steps+1,STRIDE)}
    s0=entropy(a,y0);so=s0
    clocks=[];at=0;G=L=0.
    def check(y):
        z,f,p,e=a.balances(y-y0)
        if not np.isfinite(y).all() or min(y)<0 or max(y[n:])>1 or max(abs(z+p),abs(f+p),abs(e))>3e-11:
            raise ArithmeticError('Global closed numerical moment ledger failed')
        return z,f,p,e
    for i,p in files.items():
        if not p.exists():
            if any(f.exists() for j,f in files.items() if j>i):
                raise ArithmeticError('Do not resume a discontinuous anchored checkpoint')
            break
        x=json.loads(p.read_bytes())
        if x['identity']!=identity or x['step']!=i:
            raise ArithmeticError('Different source or temporal control')
        z=np.asarray(x['state']);check(z)
        y=z;G,L=x['gross_and_limiter'];clocks=x['clocks'];at=i;so=entropy(a,y)
    for j in range(at+1,steps+1):
        x,g,l=a.step(y,h);u=T.on(x)
        r,gg,ll=a.step(u,h);v=T.on(r)
        y=T.on((y+v)/2.)
        G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if j in files or j in (steps//2,steps):
            z,d,p,e=check(y);sn=entropy(a,y)
            if sn<so-2e-13:
                raise ArithmeticError('Constrained parent redistributor may not lower total sampled entropy')
            so=sn
            if j in (steps//2,steps):
                mass=k.phi_volume*y[:n]
                clocks.append(dict(tGamma=.01 if j==steps//2 else .02,N_scalar=z,N_daughter_added=d,
                    N_parent_removed=-p,energy_reclosure_absolute=e,entropy_gain=sn-s0,
                    scalar_cold_fraction=float(mass[k.avg_q<.1].sum()/z)))
            if j in files:
                p=files[j];tmp=p.with_suffix('.json.tmp')
                tmp.write_text(json.dumps(dict(identity=identity,step=j,clocks=clocks,
                   gross_and_limiter=[G,L],state=y.tolist()),indent=2,allow_nan=False)+'\n')
                tmp.replace(p)
    if [z['tGamma'] for z in clocks]!=[.01,.02]:
        raise ArithmeticError('Require both comparison clocks')
    return dict(scope='Instant thermal shape redistribution with unchanged parent number and energy. Numerical limiting control, no elastic scattering rate.',
                identity=identity,clocks=clocks,limiter=L/G,state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('static',type=Path);p.add_argument('checkpoints',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
