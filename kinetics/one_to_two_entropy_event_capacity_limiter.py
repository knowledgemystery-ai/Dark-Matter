"""Positive finite step from common event weights, with explicit capacity activity."""
import argparse
import json
import numpy as np

from one_to_two_partial_burst_control import daughter_seed
from one_to_two_entropy_event_trial import model

SAFETY=1-64*np.finfo(float).eps


def factor(available,demand):
    a=np.ones_like(available)
    np.divide(SAFETY*available,demand,out=a,where=demand>0)
    return np.minimum(a,1.)


class Stage:
    def __init__(self,k):
        self.k=k
        self.n=k.nq
        self.s=[(k.ip+i,k.ic+j,(k.wp if i else 1-k.wp)*(k.wc if j else 1-k.wc))
                for i in (0,1) for j in (0,1)]

    def step(self,y,h):
        k=self.k;n=self.n
        p=y[:n];c=y[n:]
        z,g,_=k.event(y)
        minus=-np.minimum(z,0)*h
        plus=np.maximum(z,0)*h
        ps=np.zeros(n);cs=np.zeros(n);cp=np.zeros(n)
        for ip,ic,w in self.s:
            ps+=np.bincount(ip,weights=w*minus,minlength=n)
            cs+=np.bincount(ic,weights=w*minus,minlength=n)
            cp+=np.bincount(ic,weights=w*plus,minlength=n)
        a=factor(p*k.phi_volume,ps)
        b=factor(c*k.chi_volume,cs)
        u=factor((1-c)*k.chi_volume,cp)
        lm=np.ones_like(z);lp=np.ones_like(z)
        for ip,ic,w in self.s:
            lm=np.minimum(lm,np.where(w>0,np.minimum(a[ip],b[ic]),1.))
            lp=np.minimum(lp,np.where(w>0,u[ic],1.))
        q=z*np.where(z<0,lm,lp)
        dp=np.zeros(n);dc=np.zeros(n)
        for ip,ic,w in self.s:
            dp+=np.bincount(ip,weights=w*q,minlength=n)
            dc+=np.bincount(ic,weights=w*q,minlength=n)
        y1=y+h*np.r_[dp/k.phi_volume,dc/k.chi_volume]
        if not np.isfinite(y1).all() or y1.min()<0 or y1[n:].max()>1:
            raise ArithmeticError('Actual explicit substage must satisfy capacities without clipping')
        return y1,float(np.dot(k.parentE,q)),float(np.dot(k.parentE,g)),float(np.dot(k.parentE,abs(z-q)))


def run(g,xi,steps,age=.001,kernel_override=None):
    k=model(g) if kernel_override is None else kernel_override;k.gate()
    n=k.nq;t=age;h=t/steps
    seed=daughter_seed(k,xi)
    y=np.r_[np.zeros(n),seed]
    A=Stage(k)
    w=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q]
    e0=np.dot(w,y)
    energy=gross=removed=0.
    max_fraction=0.
    for _ in range(steps):
        p,E,G,D=A.step(y,h)
        u,E0,G0,D0=A.step(p,h)
        y=(y+u)/2
        energy+=.5*h*(E+E0);gross+=.5*h*(G+G0);removed+=.5*h*(D+D0)
        max_fraction=max(max_fraction,D/max(G,1e-100),D0/max(G0,1e-100))
    born=float(np.dot(k.phi_volume,y[:n]))
    dc=np.dot(k.chi_volume,y[n:]-seed)
    en=float(np.dot(w,y)-e0)
    derr=abs(energy-en)/max(gross,1e-100)
    counting=abs(born-dc)/max(born,1e-100)
    if max(derr,counting)>2e-8:
        raise ArithmeticError('Finite multistep number/energy ledger failed')
    return dict(scope='Trial tGamma=.001; accepted capacity-limited steps preserve event count and energy, convergence not implied.' if t==.001 else 'Finite capacity-limited step trial; neither equilibrium nor continuum claimed.',
                grid_index=g,seed=xi,n_steps=steps,tGamma=t,n_generated=born,
                cold_fraction=float(np.dot(k.phi_volume*y[:n],k.avg_q<.1)/born),
                scalar_mean_q=float(np.dot(k.phi_volume*y[:n],k.avg_q)/born),
                integrated_gross_energy_removed_fraction=removed/max(gross,1e-100),
                largest_single_stage_gross_energy_removed_fraction=max_fraction,
                relative_energy_reclosure=derr,paired_number_relative_error=float(counting),
                finest_fermion_occupancy=float(np.max(y[n:])),terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('grid',type=int,choices=(0,1,2));p.add_argument('seed',type=float);p.add_argument('steps',type=int)
    p.add_argument('--age',type=float,default=.001)
    a=p.parse_args()
    if not 0<a.age<=.02 or a.steps<1 or a.steps>16000:p.error('positive bounded step count required')
    print(json.dumps(run(a.grid,a.seed,a.steps,a.age),indent=2,allow_nan=False))
