"""Hold every G240 dual-mass event location and weight fixed on G360."""
import argparse
import json
from hashlib import sha256
from pathlib import Path

import numpy as np
from one_to_two_both_massive_conservative import BothMassive,admit
from one_to_two_both_massive_seed_threshold import Model
from one_to_two_massive_donor_event_stage import Trial,build,interpolation,moment_sample
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_massive_donor_closed_flow import atom


def signature(k):
    h=sha256()
    for x in (k.parentE,k.qphi,k.direct_phi_energy,k.direct_chi_energy,k.rateprefactor,k.parent_fermi):
        h.update(np.asarray(x,dtype='<f8').tobytes())
    return h.hexdigest()


class FrozenG360(BothMassive):
    def __init__(self,u):
        super().__init__(u)
        initial=signature(self)
        c=build(2,receiving_n=360)
        for a in ('nq','edges','avg_q','phi_volume','chi_volume'):
            setattr(self,a,getattr(c,a))
        def energy(m):
            e,w=moment_sample(self.edges,m,32)
            return np.sum(e*w,axis=1)/np.sum(w,axis=1)
        self.phi_energy=energy(self.toy.mu)
        self.chi_energy=energy(self.m)
        self.ip,self.wp=interpolation(self.direct_phi_energy,self.phi_energy)
        self.ic,self.wc=interpolation(self.direct_chi_energy,self.chi_energy)
        if initial!=signature(self):
            raise ArithmeticError('Exact event vectors must never change')


def run(scalar,steps,checkpoints=None):
    grid=360; k=FrozenG360(scalar); ident=admit(k)
    if not steps:return ident
    A=FactorizedStage(k);n=k.nq;y0=k.seed();y=y0.copy()
    E=G=L=0.;records=[];h=.02/steps
    a,b=k.edges[:-1],k.edges[1:]
    cold=np.maximum(np.minimum(.003,b)**3-a**3,0)/(b**3-a**3)
    manifest=dict(static=ident,scalar=scalar,steps=steps,receivers=grid,source_event_sha256=signature(k),source_receivers=240,source_hashes={
        q.name:sha256(q.read_bytes()).hexdigest() for q in map(Path,
        (__file__,Model.window.__code__.co_filename,Trial.event.__code__.co_filename,A.step.__code__.co_filename))})
    if checkpoints is not None:
        checkpoints.mkdir(parents=True,exist_ok=True)
    files={i:checkpoints/f'u{round(scalar*1000)}-f{grid}-n{steps}-i{i}.json' for i in range(2000,steps+1,2000)} if checkpoints else {}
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
    p.add_argument('steps',type=int,choices=(0,8000,16000))
    p.add_argument('--checkpoints',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
