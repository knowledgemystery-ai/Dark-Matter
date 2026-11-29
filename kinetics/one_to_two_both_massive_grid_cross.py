"""Regenerate q/E with a separately varied finite dual-mass receiving mesh."""
import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.special import expit,roots_legendre

from one_to_two_both_massive_seed_threshold import Model
from one_to_two_massive_donor_event_stage import M,G,Trial,build,interpolation,moment_sample,parts,tiles,XI
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_massive_donor_closed_flow import atom


from one_to_two_both_massive_conservative import BothMassive,admit

class BothMassiveGrid(BothMassive):
    def __init__(self, u, grid, order=2):
        self.toy=s=Model(u,.1-u)
        self.m=.9*M
        chart=build(2,receiving_n=grid)
        for a in ('nq','edges','avg_q','phi_volume','chi_volume'):
            setattr(self,a,getattr(chart,a))
        ph,pw=moment_sample(self.edges,s.mu,32)
        ch,cw=moment_sample(self.edges,self.m,32)
        self.phi_energy=np.sum(ph*pw,axis=1)/np.sum(pw,axis=1)
        self.chi_energy=np.sum(ch*cw,axis=1)/np.sum(cw,axis=1)
        qbounds=lambda e:np.sqrt((e-s.mu)*(e+s.mu))
        lo=max(qbounds(self.phi_energy[0]),s.minimum)
        hi=min(qbounds(self.phi_energy[-1]),s.maximum)
        x,w=roots_legendre(order)
        qnodes,weights=tiles(parts(lo,hi,np.unique(np.r_[qbounds(self.phi_energy),s.kink,.001,.003,.01,.1])),x,w)
        En=[];Ef=[];Q=[];W=[]
        coeff=G*M*M/(4*np.pi**2*s.p)
        for qi,wi in zip(qnodes,weights,strict=True):
            e,a,b,_=s.window(qi)
            u=max(a,e+self.chi_energy[0]);v=min(a+b,e+self.chi_energy[-1])
            if v<=u:continue
            y,ww=tiles(parts(u,v,self.chi_energy+e),x,w)
            En.append(y);Ef.append(np.full_like(y,e));Q.append(np.full_like(y,qi))
            W.append(coeff*wi*qi/e*ww)
        self.parentE=np.concatenate(En); self.qphi=np.concatenate(Q)
        self.direct_phi_energy=np.concatenate(Ef)
        self.direct_chi_energy=self.parentE-self.direct_phi_energy
        self.rateprefactor=np.concatenate(W)
        self.parent_fermi=expit(-self.parentE)
        self.ip,self.wp=interpolation(self.direct_phi_energy,self.phi_energy)
        self.ic,self.wc=interpolation(self.direct_chi_energy,self.chi_energy)
        self.qlo=float(lo)

def run(scalar,grid,steps,checkpoints=None):
    k=BothMassiveGrid(scalar,grid); ident=admit(k)
    if not steps:return ident
    A=FactorizedStage(k);n=k.nq;y0=k.seed();y=y0.copy()
    E=G=L=0.;records=[];h=.02/steps
    a,b=k.edges[:-1],k.edges[1:]
    cold=np.maximum(np.minimum(.003,b)**3-a**3,0)/(b**3-a**3)
    manifest=dict(static=ident,scalar=scalar,steps=steps,receivers=grid,source_hashes={
        q.name:sha256(q.read_bytes()).hexdigest() for q in map(Path,
        (__file__,Model.window.__code__.co_filename,Trial.event.__code__.co_filename,A.step.__code__.co_filename))})
    if checkpoints is not None:
        checkpoints.mkdir(parents=True,exist_ok=True)
    files={i:checkpoints/f'u{round(scalar*1000)}-g{grid}-n{steps}-i{i}.json' for i in range(2000,steps+1,2000)} if checkpoints else {}
    at=0
    for i,p in files.items():
        if not p.exists():
            if any(q.exists() for j,q in files.items() if j>i):raise ArithmeticError('Restart gap')
            break
        c=json.loads(p.read_bytes())
        if c['identity']!=manifest or c['step']!=i:raise ArithmeticError('Restart identity mismatch')
        at=i;y=np.asarray(c['state']);E,G,L=c['integrals'];records=c['clocks']
        N,C,Q=k.moments(y-y0)
        if max(abs(N-C),abs(Q-E))/G>2e-8:raise ArithmeticError('Restart ledgers')
    for j in range(at+1,steps+1):
        u,e,g,l=A.step(y,h);v,ee,gg,ll=A.step(u,h);y=(y+v)/2
        E+=.5*h*(e+ee);G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if j in (steps//2,steps):
            N,C,Q=k.moments(y-y0);err=max(abs(N-C),abs(Q-E))/G
            R,_,_=k.event(y)
            if err>2e-8 or y.min()<0 or y[n:].max()>1:
                raise ArithmeticError('Finite state and independent energy ledger')
            records.append(dict(tGamma=j*h,N=N,cold_N_q003=float(np.dot(cold,y[:n]*k.phi_volume)),
                       total_N_rate=float(sum(R)),direct_cold_rate_q003=float(sum(R[k.qphi<.003])),
                       ledger_relative_over_gross=err,limiter_fraction=L/G))
        if j in files:atom(files[j],dict(identity=manifest,step=j,state=y.tolist(),integrals=[E,G,L],clocks=records))
    return dict(identity=manifest,scope='Finite dual-mass vacuum test at prescribed common width, fixed mother and scalar mass-shell means.',
                admission=ident,scalar_over_M=scalar,fermion_over_M=.9,steps=steps,clocks=records,terminal_state=y.tolist())



if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('scalar',type=float,choices=(.001,.05))
    p.add_argument('grid',type=int,choices=(180,240,360))
    p.add_argument('steps',type=int,choices=(0,8000,16000))
    p.add_argument('--checkpoints',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
