"""Test colder fermion seeds at locked finite-scalar kinematics and event weights."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from one_to_two_both_massive_conservative import BothMassive
from one_to_two_both_massive_closed import DualMassClosed,admit
from one_to_two_both_massive_fixed_events_grid360 import signature
from one_to_two_both_massive_initial_temperature_gain import AtXi
from one_to_two_entropy_event_trial import pair_logits
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_massive_donor_closed_flow import atom
from one_to_two_massive_donor_event_stage import M,moment_sample
from one_to_two_q_first_live_parent import Closed

PARENT=216


class ColdSeedMass(BothMassive):
    def __init__(self,xi):
        super().__init__(.05)
        self.xi=xi

    def seed(self):
        E,w=moment_sample(self.edges,self.m,32)
        c=np.sum(w*expit(-E/self.xi),axis=1)/np.sum(w,axis=1)
        return np.r_[np.zeros(self.nq),c]


class ColdSeedClosed(DualMassClosed):
    def __init__(self,xi):
        k=ColdSeedMass(xi);k.M1_T=M
        Closed.__init__(self,k,PARENT)
        self.r=.9
        self.vol_energy=np.r_[k.phi_volume*k.phi_energy,k.chi_volume*k.chi_energy,self.volume*self.en]


def run(xi,mode,steps,path):
    a=ColdSeedClosed(xi);k=a.k;n=k.nq;h=.02/steps
    ident=dict(xi=xi,mode=mode,steps=steps,mass_ratio=.05,chart=admit(a),event_sha256=signature(k),
                source_hashes={Path(s).name:sha256(Path(s).read_bytes()).hexdigest() for s in
                    (__file__,k.event.__code__.co_filename,a.step.__code__.co_filename,AtXi.injection.__code__.co_filename)})
    if ident['event_sha256']!=signature(BothMassive(.05)):
        raise ArithmeticError('Only the daughter seed may change')
    y0=a.seed() if mode=='closed' else k.seed();y=y0.copy()
    H=FactorizedStage(k)
    phi=k.phi_volume;cdf=np.maximum(np.minimum(k.edges[1:],.003)**3-k.edges[:-1]**3,0)/np.diff(k.edges**3)
    ref=AtXi(.05,xi).injection(False)
    born0=k.event(y0[:2*n])[0]
    if abs(np.sum(born0)/ref-1)>3e-4:
        raise ArithmeticError('Independent continuum spontaneous source for the changed seed')
    def step(x,dt):
        if mode=='closed':
            r,g,l=a.step(x,dt);return r,0.,g,l
        return H.step(x,dt)
    def rates(x):
        d,blocked=pair_logits(x[n:2*n],k.ic,k.wc,False)
        p,_=pair_logits(x[:n],k.ip,k.wp,True)
        if mode=='closed':
            A,bl=pair_logits(x[2*n:],a.pi,a.pw,False);r=a.event(x)[0];blocked|=bl
        else:
            A=k.parent_fermi;r=k.event(x)[0]
        pre=k.rateprefactor*A*(1-d)
        induced=k.rateprefactor*(A-d)*p
        if blocked.any() or np.max(abs(pre+induced-r))>3e-13:
            raise ArithmeticError('Independent signed-event decomposition')
        c=k.qphi<.003
        return dict(net=float(np.sum(r)),net_cold=float(np.sum(r[c])),
           induced=float(np.sum(induced)),induced_cold=float(np.sum(induced[c])),
           positive_event_count=int(np.count_nonzero(A>d)),cold_positive_event_count=int(np.count_nonzero((A>d)&c)))
    def inspect(x,E,G,L):
        if x.shape!=y0.shape or x.min()<0 or x[n:].max()>1 or not np.isfinite(x).all() or not 0<=L<=G:
            raise ArithmeticError('Finite seed and capacity state')
        if mode=='closed':
            N,C,P,e=a.balances(x-y0);err=max(abs(N+P),abs(C+P),abs(e))
        else:
            N,C,e=k.moments(x-y0);err=max(abs(N-C),abs(e-E))
        if err>2e-8*G:raise ArithmeticError('Closed or independently integrated energy witness')
        return N,err
    path.mkdir(parents=True,exist_ok=True)
    f={j:path/f'{mode}-{int(100*xi)}-n{steps}-i{j}.json' for j in range(2000,steps+1,2000)}
    E=G=L=0.;out=[];start=0
    for j,p in f.items():
        if not p.exists():
            if any(h.exists() for i,h in f.items() if i>j):raise ArithmeticError('Restart gap')
            break
        t=json.loads(p.read_bytes());y=np.asarray(t['state']);E,G,L=t['ledgers'];out=t['clocks'];start=j
        if t['identity']!=ident or t['step']!=j:raise ArithmeticError('Preserve exact seed case identity')
        inspect(y,E,G,L)
    for j in range(start+1,steps+1):
        p,e,g,l=step(y,h);u,ee,gg,ll=step(p,h);y=(y+u)/2
        E+=.5*h*(e+ee);G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if j in f or j in (steps//2,steps):
            N,err=inspect(y,E,G,L)
            if j in (steps//2,steps):
                out.append(dict(tGamma=j*h,N=N,cold_N_q003=float(cdf@(phi*y[:n])),
                                ledger_residual=err,limiter_fraction=L/G,rates=rates(y)))
            if j in f:
                atom(f[j],dict(identity=ident,step=j,state=y.tolist(),clocks=out,ledgers=[E,G,L]))
    return dict(scope='Laboratory fixed-width didactic seed comparison; no physical temperature trajectory.',
         identity=ident,seed_discrete_angular_witness=dict(receiver=float(np.sum(born0)),angular=ref,**rates(y0)),
         clocks=out,state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('xi',type=float,choices=(.98,.95))
    p.add_argument('mode',choices=('held','closed'));p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('path',type=Path);print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
