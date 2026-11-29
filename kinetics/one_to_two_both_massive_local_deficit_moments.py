"""Match both donor moments while imposing a localized initial cold-event deficit."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.integrate import quad
from scipy.optimize import brentq

from one_to_two_both_massive_conservative import BothMassive
from one_to_two_both_massive_closed import DualMassClosed,admit
from one_to_two_both_massive_fixed_events_grid360 import signature
from one_to_two_both_massive_seed_threshold import Model
from one_to_two_both_massive_seed_threshold import PMAX,G as DEG,X,W
from one_to_two_entropy_event_trial import pair_logits
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_massive_donor_closed_flow import atom
from one_to_two_massive_donor_event_stage import M,moment_sample
from one_to_two_q_first_live_parent import Closed

PARENT=216




class LocalDeficitMass(BothMassive):
    def __init__(self,packet):
        super().__init__(.05)
        nu=.0028 if packet=='subcritical' else .004
        n=self.nq;en=self.chi_energy;v=self.chi_volume
        base=super().seed()
        E,W0=moment_sample(self.edges,self.m,32)
        deficit=np.r_[np.zeros(n),np.sum(W0*expit(-(E+nu)/.99),axis=1)/np.sum(W0,axis=1)]
        x=np.clip((en-.4)/.15,0,1)
        soft=.5*(1+np.cos(np.pi*x))
        delta=soft*(deficit[n:]-base[n:])
        DN=-float(v@delta);DE=-float((v*en)@delta)
        def bump(lo,hi,capacity):
            z=np.clip((en-lo)/(hi-lo),0,1)
            u=np.sin(np.pi*z)**2;u[(z==0)|(z==1)]=0
            f=u*capacity
            return f/(v@f)
        A=bump(.65,1.7,1-base[n:]);B=bump(2.7,4.5,base[n:])
        a,b=(v*en)@A,(v*en)@B
        X0,Y0=(b*DN-DE)/(b-a),(DE-a*DN)/(b-a)
        f=base[n:]+delta+X0*A+Y0*B
        self.seed_b=np.r_[np.zeros(n),f]
        N0=float(v@base[n:]);E0=float((v*en)@base[n:])
        N=float(v@f);EE=float((v*en)@f)
        self.fit=dict(packet=packet,xi=.99,local_deficit=nu,old_N=N0,old_energy=E0,final_N=N,final_energy=EE,
                     low_removed_count=DN,low_removed_energy=DE,warm_shift_count=[X0,Y0])
        if min(f)<0 or max(f)>1 or max(abs(N-N0),abs(EE-E0))>3e-14:
            raise ArithmeticError('Matched global initial number and energy, with physical occupations')
        cold=self.qphi<.003
        if not np.array_equal(self.event(deficit)[0][cold],self.event(self.seed_b)[0][cold]):
            raise ArithmeticError('Exact same initial cold events as unconstrained deficit')

    def seed(self):
        return self.seed_b.copy()


class LocalDeficitClosed(DualMassClosed):
    def __init__(self,packet):
        k=LocalDeficitMass(packet);k.M1_T=M
        Closed.__init__(self,k,PARENT)
        self.r=.9
        self.vol_energy=np.r_[k.phi_volume*k.phi_energy,k.chi_volume*k.chi_energy,self.volume*self.en]


def run(packet,mode,steps,path):
    a=LocalDeficitClosed(packet);k=a.k;n=k.nq;h=.02/(steps or 1)
    ident=dict(fitted_seed=k.fit,mode=mode,steps=steps,mass_ratio=.05,chart=admit(a),event_sha256=signature(k),
                source_hashes={Path(s).name:sha256(Path(s).read_bytes()).hexdigest() for s in
                    (__file__,k.event.__code__.co_filename,a.step.__code__.co_filename,Model.window.__code__.co_filename)})
    if ident['event_sha256']!=signature(BothMassive(.05)):
        raise ArithmeticError('Only the daughter seed may change')
    y0=a.seed() if mode=='closed' else k.seed();y=y0.copy()
    H=FactorizedStage(k)
    phi=k.phi_volume;cdf=np.maximum(np.minimum(k.edges[1:],.003)**3-k.edges[:-1]**3,0)/np.diff(k.edges**3)
    born0=k.event(y0[:2*n])[0]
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
    init=rates(y0)
    if not steps:
        return dict(seed=k.fit,initial_rates=init)
    path.mkdir(parents=True,exist_ok=True)
    f={j:path/f'{packet}-{mode}-n{steps}-i{j}.json' for j in range(2000,steps+1,2000)}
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
    return dict(scope='Laboratory nonthermal warm-tail counterfactual, with matching initial number and energy. No physical seed.',
         identity=ident,initial_rates=init,
         clocks=out,state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('packet',choices=('subcritical','supercritical'))
    p.add_argument('mode',choices=('held','closed'));p.add_argument('steps',type=int,choices=(0,8000,16000))
    p.add_argument('path',type=Path);print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
