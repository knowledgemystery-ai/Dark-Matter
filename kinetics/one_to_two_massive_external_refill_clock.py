"""Distinguish a fixed external refill clock from the collision width rescaling."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_closed_flow import atom
from one_to_two_massive_donor_live_grid240 import MassiveClosed240,admit
from one_to_two_massive_yukawa_clocks import spin_trace
from one_to_two_q_first_parent_refill import half_refill,step

EXT=400.
STRIDE=2000


def run(mode,steps,checkpoints):
    a=MassiveClosed240();k=a.k;n=a.n
    y0=a.seed();y=y0.copy()
    target=y0[2*n:]
    ref_h=.02/steps
    width=spin_trace(.9,'scalar')['width_ratio']
    rate=EXT if mode=='fixed' else EXT*width
    dt=ref_h*width
    blend=-np.expm1(-rate*ref_h/2)
    identity=dict(steps=steps,mode=mode,width=width,external_rate_per_reference_width=rate,admission=admit(a),
         source_sha256={p.name:sha256(p.read_bytes()).hexdigest()
                        for p in map(Path,(__file__,step.__code__.co_filename,
                           a.__init__.__code__.co_filename,a.step.__code__.co_filename))})
    # Distinguish an exact pure refill from the collision and its ledgers.
    x=y.copy();x[2*n:]*=.7
    u,one=half_refill(a,x,blend,target)
    v,two=half_refill(a,u,blend,target)
    w=x[2*n:]+(target-x[2*n:])*-np.expm1(-rate*ref_h)
    change=a.balances(v-x)
    if max(abs(w-v[2*n:]))>2e-16 or max(abs(np.asarray(change[2:])-np.asarray(one)-two))>1e-16:
        raise ArithmeticError('Independent pure refill and its exact moments')
    off,ext,_,_=step(a,y,dt,0.,target)
    g,_,_=a.step(y,dt);z,_,_=a.step(g,dt)
    if not np.array_equal(off,(y+z)/2) or any(ext):
        raise ArithmeticError('Closed control at lambda=0')
    q=k.edges
    cold=np.maximum(np.minimum(.003,q[1:])**3-q[:-1]**3,0)/(q[1:]**3-q[:-1]**3)
    W=np.zeros(2);G=L=0.;rows=[];prior=0
    def check(s,w):
        N,D,P,E=a.balances(s-y0)
        e=max(abs(N+P-w[0]),abs(D+P-w[0]),abs(E-w[1]))
        if e>3e-11 or not np.isfinite(s).all() or s.min()<0 or s[n:].max()>1:
            raise ArithmeticError('Independent external number and energy budgets')
        return N,D,P,E,e
    checkpoints.mkdir(parents=True,exist_ok=True)
    save={j:checkpoints/f'{mode}-n{steps}-i{j}.json' for j in range(STRIDE,steps+1,STRIDE)}
    for j,p in save.items():
        if not p.exists():
            if any(t.exists() for i,t in save.items() if i>j):
                raise ArithmeticError('No discontinuous restart')
            break
        r=json.loads(p.read_bytes())
        if r['identity']!=identity or r['step']!=j:
            raise ArithmeticError('Two-clock identity is immutable')
        y=np.asarray(r['state']);W=np.asarray(r['external_number_energy']);G,L=r['gross_limited'];rows=r['clocks']
        check(y,W);prior=j
    for j in range(prior+1,steps+1):
        y,x,g,l=step(a,y,dt,blend,target)
        W+=x;G+=g;L+=l
        if j in save or j in (steps//2,steps):
            N,D,P,E,e=check(y,W)
            if j in (steps//2,steps):
                d,r,_=a.derivative(y)
                rows.append(dict(tGamma0=j*ref_h,tGamma_r=j*ref_h*width,N=N,cold_N_q003=float(cold@(y[:n]*k.phi_volume)),
                         generated_donor=D,parent_number_change=P,total_energy_change=E,
                         external_number=float(W[0]),external_energy=float(W[1]),budget_max_defect=e,
                         total_scalar_rate_per_reference_clock=width*float(np.dot(k.phi_volume,d[:n])),
                         direct_cold_rate_per_reference_clock=width*float(sum(r[k.qphi<.003])),
                         limiter_fraction=L/G))
            if j in save:
                atom(save[j],dict(step=j,identity=identity,external_number_energy=W.tolist(),
                                   gross_limited=[G,L],clocks=rows,state=y.tolist()))
    if [r['tGamma0'] for r in rows]!=[.01,.02]:
        raise ArithmeticError('Shared reference-clock samples')
    return dict(scope='Two illustrative external clock conventions, not a physical equilibrium or cosmology.',
                identity=identity,clocks=rows,terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode',choices=('fixed','co-scaled'));p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('checkpoints',type=Path);print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
