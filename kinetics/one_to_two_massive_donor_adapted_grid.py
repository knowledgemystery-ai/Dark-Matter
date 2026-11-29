"""Regenerate q/E event quadrature on the refined massive receiving chart."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import expit, roots_legendre

from one_to_two_massive_donor_event_stage import (
    E_HI, G, M, P_HI, XI, Trial, build, integrate, interpolation,
    moment_sample, parts, tiles,
)
from one_to_two_massive_donor_fixed_nodes_grid240 import Grid240, signature
from one_to_two_factorized_capacity_stage import FactorizedStage


class AdaptedMass(Trial):
    def __init__(self, n, order):
        self.m=.9*M
        k=build(2,receiving_n=n)
        for attr in ('nq','edges','avg_q','phi_volume','chi_volume'):
            setattr(self,attr,getattr(k,attr))
        d,w=moment_sample(self.edges,self.m,32)
        self.chi_energy=np.sum(d*w,axis=1)/np.sum(w,axis=1)
        K=(M-self.m)*(M+self.m)/2
        u,w=roots_legendre(order)
        q,v=tiles(parts(K/(E_HI+P_HI),K*(E_HI+P_HI)/M**2,
                 np.unique(np.r_[self.avg_q,.001,.003,.01,.1])),u,w)
        parents=[];scalars=[];weights=[]
        for s,t in zip(q,v,strict=True):
            low=(K*K+M*M*s*s)/(2*K*s)
            e,j=tiles(parts(low,E_HI,self.chi_energy+s),u,w)
            parents.append(e);scalars.append(np.full_like(e,s));weights.append(j*t)
        self.parentE=np.concatenate(parents);self.qphi=np.concatenate(scalars)
        self.parent_fermi=expit(-self.parentE)
        self.direct_chi_energy=self.parentE-self.qphi
        self.rateprefactor=G*M**3/(4*math.pi**2*K)*np.concatenate(weights)
        self.ip,self.wp=interpolation(self.qphi,self.avg_q)
        self.ic,self.wc=interpolation(self.direct_chi_energy,self.chi_energy)


def static(k):
    q,c=k.qphi,k.direct_chi_energy
    qq=(1-k.wp)*k.avg_q[k.ip]+k.wp*k.avg_q[k.ip+1]
    cc=(1-k.wc)*k.chi_energy[k.ic]+k.wc*k.chi_energy[k.ic+1]
    v=np.r_[1/np.expm1(k.avg_q+.12),expit(.12-k.chi_energy)]
    r,g,b=k.event(v)
    eq=float(np.max(np.abs(r)/g))
    affine=float(np.max(np.abs(qq+cc-k.parentE)))
    if min(k.rateprefactor)<=0 or min(c)<k.m-3e-14 or b.any() or eq>5e-14 or affine>2e-14:
        raise ArithmeticError('Require positive support, detailed balance and affine energy')
    y=k.seed()
    direct=k.rateprefactor*k.parent_fermi*expit(c/XI)
    receive,_,b=k.event(y)
    if b.any():
        raise ArithmeticError('Seeded receiver ratio must be defined')
    samples=[]
    for cut in (.001,.003,.01,.1):
        idx=q<cut;ref=integrate(k.m,cut,True)['direct_q_E']
        a,b=float(sum(direct[idx])),float(sum(receive[idx]))
        if abs(a/ref-1)>3e-5 or abs(b/ref-1)>2e-4:
            raise ArithmeticError('Cold seeded continuum cross-check failed')
        samples.append(dict(cut=cut,direct=a,receiving=b,exact_continuum=ref))
    return dict(receivers=k.nq,events=len(q),event_vector_sha256=signature(k),
                detailed_balance_relative=eq,affine_event_energy_absolute=affine,seeded_source=samples)


def audit():
    anchor=Trial(.9*M); same=AdaptedMass(180,2)
    if signature(anchor)!=signature(same):
        raise ArithmeticError('G180 freshly built anchor must be bitwise identical')
    present=[static(c) for c in (anchor,Grid240(.9*M),AdaptedMass(240,2),AdaptedMass(240,3))]
    if len({r['event_vector_sha256'] for i,r in enumerate(present) if i!=1})!=3:
        raise ArithmeticError('Require distinct refined adapted node identities')
    return dict(scope='Pure fixed-bath massive-donor benchmark, m/M=.9. Same width and geometry; vary chart and event quadrature.',
                cases=dict(zip(('G180_o2','G240_fixed','G240_o2','G240_o3'),present,strict=True)))


def flow(order,steps):
    k=AdaptedMass(240,order); identity=static(k)
    A=FactorizedStage(k); y0=k.seed(); y=y0.copy(); n=k.nq
    lo,hi=k.edges[:-1],k.edges[1:]
    cut=np.maximum(np.minimum(hi,.003)**3-lo**3,0)/(hi**3-lo**3)
    E=G=L=0.; rows=[];h=.02/steps
    for j in range(1,steps+1):
        u,e,g,l=A.step(y,h);v,ee,gg,ll=A.step(u,h);y=(y+v)/2
        E+=.5*h*(e+ee);G+=.5*h*(g+gg);L+=.5*h*(l+ll)
        if j in (steps//2,steps):
            N,C,Q=k.moments(y-y0)
            err=max(abs(N-C),abs(Q-E))/G
            z=y[:n]*k.phi_volume
            R,_,_=k.event(y); dz=k.expand(R)[:n]*k.phi_volume
            if err>2e-8 or min(y)<0 or max(y[n:])>1:
                raise ArithmeticError('Nonconservative or nonphysical coarse state')
            rows.append(dict(tGamma=j*h,N=N,cold_N_q003=np.dot(cut,z),mean_scalar_q=np.dot(z,k.avg_q)/N,
                    total_N_prime=sum(dz),cold_N_prime_q003=np.dot(cut,dz),
                    energy_count_relative_over_gross=err,limited_fraction=L/G))
    return dict(scope='Regenerated massive-donor q/E receiving quadrature, fixed parent and width.',
                identity=identity,qE_tensor_order=order,steps=steps,clocks=rows,terminal_state=y.tolist())


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--order',type=int,choices=(2,3))
    a.add_argument('--steps',type=int,choices=(8000,16000))
    p=a.parse_args()
    if (p.order is None)!=(p.steps is None):
        a.error('--order and --steps must be specified together')
    print(json.dumps(audit() if p.order is None else flow(p.order,p.steps),indent=2,allow_nan=False))
