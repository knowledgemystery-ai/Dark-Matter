"""Positive conservative q/E reference with separate massive donor energy means."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import expit, roots_legendre

from one_to_two_entropy_event_trial import pair_logits
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_q_first_geometry_fixture import build, parts, tiles
from one_to_two_massive_donor_q_coordinate import M, E_HI, P_HI, integrate

XI=.99
G=4.
GRID=180


def deposit(lo,t,v,n):
    return np.bincount(lo,weights=(1-t)*v,minlength=n)+np.bincount(lo+1,weights=t*v,minlength=n)


def interpolation(q,e):
    i=np.clip(np.searchsorted(e,q)-1,0,len(e)-2)
    t=(q-e[i])/(e[i+1]-e[i])
    if min(t)<0 or max(t)>1:
        raise ArithmeticError('Event energy outside receiving means')
    return i,t


def moment_sample(edges,m,nodes):
    p,w=roots_legendre(nodes)
    a,b=edges[:-1,None],edges[1:,None]
    q=(a+b+(b-a)*p)/2
    weight=w*q*q*(b-a)/2
    return np.hypot(q,m),weight


class Trial:
    def __init__(self,m,order=2):
        self.m=m
        K=(M-m)*(M+m)/2.
        if K<=0:
            raise ValueError('Physical disjoint support required')
        b=build(2)
        for a in ('nq','edges','avg_q','phi_volume','chi_volume'):
            setattr(self,a,getattr(b,a))
        self.chi_energy=self.avg_q.copy()
        if m>0:
            d,w=moment_sample(self.edges,m,32)
            self.chi_energy=np.sum(d*w,axis=1)/np.sum(w,axis=1)
        elif order==2:
            for a in ('qphi','qchi','parentE','parent_fermi','rateprefactor','ip','wp','ic','wc'):
                setattr(self,a,getattr(b,a))
            self.direct_chi_energy=self.qchi
            return
        u,w=roots_legendre(order)
        amin=K/(E_HI+P_HI);amax=K*(E_HI+P_HI)/M**2
        q,v=tiles(parts(amin,amax,np.unique(np.r_[self.avg_q,.001,.003,.01,.1])),u,w)
        x=[];y=[];weights=[]
        for s,t in zip(q,v,strict=True):
            low=(K*K+M*M*s*s)/(2*K*s)
            e,j=tiles(parts(low,E_HI,self.chi_energy+s),u,w)
            x.append(e);y.append(np.full_like(e,s));weights.append(j*t)
        self.parentE=np.concatenate(x);self.qphi=np.concatenate(y)
        self.parent_fermi=expit(-self.parentE)
        self.direct_chi_energy=self.parentE-self.qphi
        self.rateprefactor=G*M**3/(4*math.pi**2*K)*np.concatenate(weights)
        if min(self.rateprefactor)<=0 or min(self.direct_chi_energy)<m-3e-14:
            raise ArithmeticError('Exact positive event support required')
        self.ip,self.wp=interpolation(self.qphi,self.avg_q)
        self.ic,self.wc=interpolation(self.direct_chi_energy,self.chi_energy)

    def seed(self):
        E,w=moment_sample(self.edges,self.m,32)
        f=np.sum(w*expit(-E/XI),axis=1)/np.sum(w,axis=1)
        return np.r_[np.zeros(self.nq),f]

    def event(self,y,stimulated=True):
        n=self.nq
        p,_=pair_logits(y[:n],self.ip,self.wp,True)
        c,b=pair_logits(y[n:],self.ic,self.wc,False)
        a=self.parent_fermi
        F=a*(1-c)*(1+p if stimulated else 1.)
        I=(1-a)*c*p
        return np.where(b,0,self.rateprefactor*(F-I)),self.rateprefactor*(F+I),b

    def expand(self,r):
        n=self.nq
        return np.r_[deposit(self.ip,self.wp,r,n)/self.phi_volume,deposit(self.ic,self.wc,r,n)/self.chi_volume]

    def moments(self,x):
        n=self.nq
        return np.asarray([np.dot(x[:n],self.phi_volume),np.dot(x[n:],self.chi_volume),
             np.dot(x[:n],self.phi_volume*self.avg_q)+np.dot(x[n:],self.chi_volume*self.chi_energy)])


def observe(m, order=2):
    k=Trial(m,order);n=k.nq
    eq=np.r_[1/np.expm1(k.avg_q+.12),expit(.12-k.chi_energy)]
    z,g,b=k.event(eq)
    balance=float(np.max(abs(z)/np.maximum(g,1e-200)))
    q=k.qphi<.001
    direct=np.sum((k.rateprefactor*k.parent_fermi*expit(k.direct_chi_energy/XI))[q])
    exact=integrate(m,.001,True)['direct_q_E']
    forward=float(direct/exact-1.)
    y=k.seed()
    actual0=float(np.sum(k.event(y)[0][q]))
    seed_number=float(np.dot(y[n:],k.chi_volume))
    seedref=G/(2*math.pi**2)*quad(lambda p:p*p*expit(-math.hypot(p,m)/XI),k.edges[0],k.edges[-1],
                                 epsabs=2e-13,epsrel=2e-12)[0]
    j=y.copy();j[:n]=np.linspace(.01,4.,n);j[:n:3]=0
    j[n::3]=0;j[n+1::3]=1.
    zz,gg,bb=k.event(j);t=k.expand(zz)
    a,c,e=k.moments(t)
    dad=[abs(a-c)/sum(gg),abs(e-np.dot(k.parentE,zz))/np.dot(k.parentE,gg)]
    if (balance>1e-13 or b.any() or max(dad)>3e-13 or min(t[j==0])<-1e-14
        or max(t[n:][j[n:]==1])>1e-14 or abs(seed_number/seedref-1)>1e-11 or abs(forward)>3e-5):
        raise ArithmeticError('Conservative massive-donor static gate failed')
    Z,E,gross,L=FactorizedStage(k).step(j,.001)
    u,v,en=k.moments(Z-j)
    if max(abs(u-v),abs(en-.001*E))>2e-10 or min(Z)<0 or max(Z[n:])>1:
        raise ArithmeticError('Finite capacity stage must use the matching massive energy ledger')
    return dict(mass_over_parent=m/M,event_order=order,events=len(k.wp),
        limited_step_fraction=L/gross,limited_paired_and_energy_absolute_residual=[float(abs(u-v)),float(abs(en-.001*E))],
        common_beta_and_opposite_mu_relative_event_residual=balance,
        paired_number_and_energy_relative_residuals=[float(x) for x in dad],
        independent_seed_number_relative_error=seed_number/seedref-1.,
        direct_seeded_cold_source=float(direct),receiver_seeded_cold_source=actual0,
        exact_continuum_seeded_cold_source=exact,direct_cold_source_relative_error=forward,
        receiver_cold_source_relative_error=actual0/exact-1.,
        min_energy_D=float(min(k.direct_chi_energy)),min_receiver_energy_D=float(min(k.chi_energy)))


def run():
    return dict(scope='Static positive q/E massless scalar and massive daughter; fixed parent, no time evolution.',rows=[observe(M*m) for m in (0.,.5,.9)])


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
