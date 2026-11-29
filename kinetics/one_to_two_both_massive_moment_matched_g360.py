"""Regenerated G360 held witness of two warm initial seeds with identical moments."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.optimize import brentq

from one_to_two_both_massive_grid_cross import BothMassiveGrid
from one_to_two_both_massive_conservative import admit
from one_to_two_both_massive_fixed_events_grid360 import signature
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_massive_donor_closed_flow import atom
from one_to_two_massive_donor_event_stage import moment_sample


class MomentSeedG360(BothMassiveGrid):
    def seed(self):
        return self.seed_b.copy()

    def __init__(self,packet):
        self.packet=packet
        super().__init__(.05,360)
        E,w=moment_sample(self.edges,self.m,32)
        n=self.nq;v=self.chi_volume
        old=super().seed()[n:]
        target=float(v@old)
        def cells(mu):
            return np.sum(w*expit((mu-E)/.95),axis=1)/np.sum(w,axis=1)
        mu=brentq(lambda z:float(v@cells(z))-target,0,.25,xtol=3e-15)
        self.seed_b=np.r_[np.zeros(n),cells(mu)]
        self.fit=dict(mu_positive=mu,old_N=target,new_N=float(v@self.seed_b[n:]),
                      old_energy=float((v*self.chi_energy)@old),new_energy=float((v*self.chi_energy)@self.seed_b[n:]))
        n=self.nq;en=self.chi_energy;v=self.chi_volume
        base=self.seed_b.copy()
        f=self.seed_b[n:]
        band=((.5,1.55),(2.4,4.5)) if packet=='wide' else ((.65,1.8),(3.,5.2))
        def bump(lo,hi):
            x=(en-lo)/(hi-lo)
            y=np.zeros_like(x);m=(x>0)&(x<1)
            y[m]=np.sin(np.pi*x[m])**2
            return y
        remove=bump(*band[0])*f
        add=bump(*band[1])*(1-f)
        remove/=v@remove;add/=v@add
        energy_gap=float((v*en)@(add-remove));gap=self.fit['old_energy']-self.fit['new_energy']
        transfer=gap/energy_gap
        f+=transfer*(add-remove)
        N=float(v@f);E=float((v*en)@f)
        self.fit.update(warm_bands=[list(b) for b in band],number_shifted=transfer,
                        final_N=N,final_energy=E,packet=packet)
        if min(f)<0 or max(f)>1 or max(abs(N-self.fit['old_N']),abs(E-self.fit['old_energy']))>3e-14:
            raise ArithmeticError('Both independent moments and Pauli caps')
        q=self.qphi<.003
        if not np.array_equal(self.event(base)[0][q],self.event(self.seed_b)[0][q]):
            raise ArithmeticError('Change warm tail only, retain exact cold initial events')


def run(packet,steps,path):
    k=MomentSeedG360(packet);initial=admit(k);n=k.nq;A=FactorizedStage(k)
    ref=k.seed(); y=ref.copy(); h=.02/steps
    E=G=L=0.;rows=[];prior=0
    w=np.maximum(np.minimum(.003,k.edges[1:])**3-k.edges[:-1]**3,0)/np.diff(k.edges**3)
    id=dict(packet=packet,steps=steps,grid=360,fit=k.fit,event_sha256=signature(k),
            static=initial,worker_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    path.mkdir(parents=True,exist_ok=True)
    files={i:path/f'{packet}-n{steps}-i{i}.json' for i in range(2000,steps+1,2000)}
    def val(x,E,G):
        N,D,Q=k.moments(x-ref)
        if max(abs(N-D),abs(Q-E))>2e-8*G or x.min()<0 or x[n:].max()>1 or not np.isfinite(x).all():
            raise ArithmeticError('Recovered supported paired count and integrated bath energy')
        return N
    for i,f in files.items():
        if not f.exists():
            if any(k.exists() for n0,k in files.items() if n0>i):raise ArithmeticError('Require contiguous immutable prefix')
            break
        c=json.loads(f.read_bytes());y=np.asarray(c['state']);E,G,L=c['ledgers'];rows=c['clocks'];prior=i
        if c['identity']!=id:raise ArithmeticError('Exact identity')
        val(y,E,G)
    for i in range(prior+1,steps+1):
        u,e,g,l=A.step(y,h);z,ee,gg,ll=A.step(u,h);y=(y+z)/2
        E+=.5*h*(e+ee);G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if i in files or i in (steps//2,steps):
            N=val(y,E,G)
            if i in (steps//2,steps):
                r=k.event(y)[0]
                rows.append(dict(tGamma=i*h,N=N,cold_N_q003=float(w@(k.phi_volume*y[:n])),
                                 total_rate=float(np.sum(r)),direct_cold_rate=float(np.sum(r[k.qphi<.003])),limiter=L/G))
            if i in files:atom(files[i],dict(identity=id,step=i,state=y.tolist(),ledgers=[E,G,L],clocks=rows))
    return dict(identity=id,clocks=rows,state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('packet',choices=('wide','alternate'));p.add_argument('steps',type=int,choices=(8000,16000))
    p.add_argument('path',type=Path);print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
