"""Vary only the mother receiving mesh at the exact massive G240 event nodes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import xlogy

from one_to_two_massive_donor_adapted_grid import AdaptedMass
from one_to_two_massive_donor_closed import M
from one_to_two_massive_donor_closed_flow import atom
from one_to_two_massive_donor_live_grid240 import MassiveClosed240,admit
from one_to_two_q_first_live_parent import Closed

STRIDE=2000


class ParentLadder(MassiveClosed240):
    def __init__(self,p):
        k=AdaptedMass(240,2)
        k.M1_T=M
        Closed.__init__(self,k,p)
        self.r=.9
        self.vol_energy=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.chi_energy,self.volume*self.en]


def run(shells,steps,checkpoints):
    A=ParentLadder(shells);k=A.k;n=A.n
    st=admit(A)
    ident=dict(parent_shells=shells,steps=steps,admission=st,source_hashes={
        q.name:sha256(q.read_bytes()).hexdigest() for q in map(Path,
        (__file__,A.step.__code__.co_filename,k.__init__.__code__.co_filename,A.balances.__code__.co_filename))})
    v,w=k.phi_volume,k.chi_volume
    a,b=k.edges[:-1],k.edges[1:]
    cold=np.maximum(np.minimum(.003,b)**3-a**3,0)/(b**3-a**3)
    def entropy(y):
        x=y[:n];j=np.zeros_like(x);np.divide(1.,x,out=j,where=x>1e-300)
        def f(z):return -xlogy(z,z)-xlogy(1-z,1-z)
        return float(v@(np.log1p(x)+x*np.log1p(j))+w@f(y[n:2*n])+A.volume@f(y[2*n:]))
    y0=A.seed();y=y0.copy();s0=entropy(y0);last=s0
    G=L=0.;rows=[];prior=0;h=.02/steps
    def check(y,G,L):
        N,D,P,E=A.balances(y-y0)
        if (y.shape!=(2*n+shells,) or not np.isfinite(y).all() or y.min()<0 or y[n:].max()>1
            or not 0<=L<=G or max(abs(N+P),abs(D+P),abs(E))>2e-8*G):
            raise ArithmeticError('Closed independent ledger and physical capacities')
        return N,abs(E)
    checkpoints.mkdir(parents=True,exist_ok=True)
    fs={j:checkpoints/f'pc{shells}-n{steps}-i{j}.json' for j in range(STRIDE,steps+1,STRIDE)}
    for j,p in fs.items():
        if not p.exists():
            if any(q.exists() for i,q in fs.items() if i>j):
                raise ArithmeticError('Missing interior restart')
            break
        u=json.loads(p.read_bytes())
        if u['identity']!=ident or u['step']!=j:
            raise ArithmeticError('Immutable run identity')
        y=np.asarray(u['state']);G,L=u['gross_and_limiter'];prior=j;rows=u['clocks']
        check(y,G,L);s=entropy(y)
        if abs(s-u['entropy'])>2e-14 or s<last-2e-13:raise ArithmeticError('Restart entropy')
        last=s
    for j in range(prior+1,steps+1):
        x,g,l=A.step(y,h);z,gg,ll=A.step(x,h);y=(y+z)/2
        G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if j in fs or j in (steps//2,steps):
            N,E=check(y,G,L);s=entropy(y)
            if s<last-2e-13:raise ArithmeticError('Entropy sampling')
            last=s
            if j in (steps//2,steps):
                d,r,g=A.derivative(y)
                rows.append(dict(tGamma=j*h,N=N,cold_N_q003=float(cold@(v*y[:n])),
                  total_slope=float(sum(v*d[:n])),projected_cold_slope=float(cold@(v*d[:n])),
                  direct_cold_slope=float(sum(r[k.qphi<.003])),energy_absolute_residual=E,
                  entropy_increase=s-s0,limiter_fraction=L/G))
            if j in fs:
                atom(fs[j],dict(step=j,identity=ident,clocks=rows,state=y.tolist(),
                                gross_and_limiter=[G,L],entropy=s))
    if [r['tGamma'] for r in rows]!=[.01,.02]:raise ArithmeticError('Both clock samples')
    return dict(scope='Fixed-width closed parent numerical basis ladder; q/E daughter event positions and weights fixed.',
                identity=ident,clocks=rows,terminal_state=y.tolist())


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('shells',type=int,choices=(144,216,300))
    a.add_argument('steps',type=int,choices=(8000,16000))
    a.add_argument('checkpoints',type=Path);p=a.parse_args()
    print(json.dumps(run(**vars(p)),indent=2,allow_nan=False))
