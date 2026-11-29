"""Finite closed 1<->2 capacity event control using the original q/E nodes."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import expit, roots_legendre

from one_to_two_entropy_event_capacity_limiter import factor
from one_to_two_entropy_event_trial import pair_logits
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build


def parent_basis(shells,m):
    if shells<60:
        raise ValueError('Independent retained parent receiver needs at least 60 shells')
    lead=np.r_[0.,np.geomspace(1e-6,.03,20)]
    edges=np.r_[lead,np.geomspace(.03,32.,shells+1-len(lead)+1)[1:]]
    if len(edges)!=shells+1:
        raise ArithmeticError('Unexpected parent grid')
    pm,wh=roots_legendre(20)
    a,b=edges[:-1],edges[1:]
    p=(a[:,None]+b[:,None]+(b-a)[:,None]*pm)/2
    qp=wh*p*p*(b-a)[:,None]/2
    e=np.hypot(p,m)
    en=np.sum(qp*e,axis=1)/np.sum(qp,axis=1)
    v=2*(b**3-a**3)/(3*math.pi**2)
    truth=np.sum(qp*e*expit(-e),axis=1)*2/math.pi**2
    return en,v,truth,edges


def two_nodes(lo,w,size):
    if not np.isfinite(w).all() or min(w)<0 or max(w)>1 or min(lo)<0 or max(lo)+1>=size:
        raise ArithmeticError('Nonnegative on-domain barycentric weights required')
    return lo,lo+1,1-w,w,size


def deposit(h,y):
    a,b,c,d,n=h
    return np.bincount(a,weights=c*y,minlength=n)+np.bincount(b,weights=d*y,minlength=n)


def take_min(h,f):
    i,j,a,b,_=h
    return np.minimum(np.where(a>0,f[i],1.),np.where(b>0,f[j],1.))


class Closed:
    def __init__(self,k,parent_shells=144):
        self.k=k;n=k.nq
        self.en,self.volume,_,self.edges=parent_basis(parent_shells,k.M1_T)
        E=k.parentE
        lo=np.clip(np.searchsorted(self.en,E)-1,0,parent_shells-2)
        t=(E-self.en[lo])/(self.en[lo+1]-self.en[lo])
        self.ps=two_nodes(lo,t,parent_shells)
        self.ks=two_nodes(k.ic,k.wc,n)
        self.ss=two_nodes(k.ip,k.wp,n)
        self.n=n
        self.pi=lo;self.pw=t

    def seed(self):
        k=self.k
        return np.r_[np.zeros(self.n),daughter_seed(k,.99),expit(-self.en)]

    def event(self,y):
        n=self.n;k=self.k
        s,f,p=y[:n],y[n:2*n],y[2*n:]
        u,_=pair_logits(s,k.ip,k.wp,True)
        v,b=pair_logits(f,k.ic,k.wc,False)
        a,c=pair_logits(p,self.pi,self.pw,False)
        blocked=b|c
        up=a*(1-v)*(1+u);dn=(1-a)*v*u
        return np.where(blocked,0,k.rateprefactor*(up-dn)),k.rateprefactor*(up+dn),blocked

    def derivative(self,y):
        z,g,_=self.event(y)
        return self.extent(z),z,g

    def extent(self,q):
        k=self.k
        return np.r_[deposit(self.ss,q)/k.phi_volume,deposit(self.ks,q)/k.chi_volume,-deposit(self.ps,q)/self.volume]

    def balances(self,c):
        k=self.k;n=self.n
        s=float(np.dot(k.phi_volume,c[:n]))
        f=float(np.dot(k.chi_volume,c[n:2*n]))
        a=float(np.dot(self.volume,c[2*n:]))
        return (s,f,a,float(np.dot(np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q,self.volume*self.en],c)))

    def step(self,y,h):
        k=self.k;n=self.n
        S,F,A=y[:n],y[n:2*n],y[2*n:]
        z,g,_=self.event(y)
        m=-np.minimum(z,0)*h
        p=np.maximum(z,0)*h
        sf=factor(S*k.phi_volume,deposit(self.ss,m))
        ff=factor(F*k.chi_volume,deposit(self.ks,m))
        fp=factor((1-F)*k.chi_volume,deposit(self.ks,p))
        af=factor(A*self.volume,deposit(self.ps,p))
        ap=factor((1-A)*self.volume,deposit(self.ps,m))
        lm=np.minimum(np.minimum(take_min(self.ss,sf),take_min(self.ks,ff)),take_min(self.ps,ap))
        lp=np.minimum(take_min(self.ks,fp),take_min(self.ps,af))
        w=z*np.where(z<0,lm,lp)
        u=y+h*self.extent(w)
        if not np.isfinite(u).all() or min(u)<0 or max(u[n:])>1:
            raise ArithmeticError('No clipping: both fermion capacities and scalar positivity must hold')
        return u,float(np.dot(k.parentE,g)),float(np.dot(k.parentE,abs(z-w)))


def admission(parent_shells):
    k=build(2);A=Closed(k,parent_shells);n=A.n
    y=A.seed()
    reference=np.r_[np.linspace(.01,2.,n),y[n:2*n]]
    f=k.event(reference)[0]
    v=A.event(np.r_[reference,y[2*n:]])[0]
    g=A.event(np.r_[reference,y[2*n:]])[1]
    frozen_delta=float(np.max(abs(f-v)/np.maximum(g,1e-100)))
    eq=np.r_[1/np.expm1(k.avg_q+.1),expit(.04-k.avg_q),expit(-.06-A.en)]
    z,g,b=A.event(eq)
    equilibrium=float(np.max(abs(z)/np.maximum(g,1e-100)))
    if frozen_delta>3e-14 or equilibrium>3e-14 or b.any():
        raise ArithmeticError('Exact original held-parent operator and chemical equilibrium must reproduce')
    z=y.copy();z[:n]=np.linspace(0.,6.,n);z[:n:3]=0.
    daughter=z[n:2*n];parent=z[2*n:]
    daughter[::3]=parent[::3]=0
    daughter[1::3]=parent[1::3]=1
    d,zz,gg=A.derivative(z)
    if min(d[:n][z[:n]==0])<-1e-14 or min(d[n:][z[n:]==0])<-1e-14 or max(d[n:][z[n:]==1])>1e-14:
        raise ArithmeticError('Zero/full fermion and empty scalar capacity faces must point inwards')
    a,b,c,e=A.balances(d);gross=float(np.sum(gg));em=float(np.dot(k.parentE,gg))
    defects=[abs(a+c)/gross,abs(b+c)/gross,abs(e)/em]
    if max(defects)>3e-13:
        raise ArithmeticError('Exact two number invariants and total energy required')
    out,G,L=A.step(z,.001)
    a,b,c,e=A.balances(out-z)
    if max(abs(a+c),abs(b+c),abs(e))>2e-12:
        raise ArithmeticError('Limited step still satisfies exact total ledgers')
    exact,err=quad_vec(lambda p: np.asarray([p*p,p*p*np.hypot(p,k.M1_T)])*2/math.pi**2*expit(-np.hypot(p,k.M1_T)),
                       0.,32.,epsabs=1e-14,epsrel=1e-11)
    v=A.volume*A.seed()[2*n:]
    return dict(scope='Static closed massless-daughter fixed Minkowski 1<->2 check; no finite parent trajectory here.',
        daughter_scalar_shells=n,parent_shells=parent_shells, positive_events=len(k.qphi),
        source_held_parent_max_relative_gross_difference=frozen_delta,equilibrium_relative_gross_residual=equilibrium,
        signed_boundary_relative_moment_defects=defects,limited_step_fraction=L/G,
        limited_step_absolute_moment_defects=[abs(a+c),abs(b+c),abs(e)],
        seed_parent_number_rel_error=float(v.sum()/exact[0]-1.),seed_parent_energy_rel_error=float(np.dot(v,A.en)/exact[1]-1.),
        source_parent_momentum_range=[float(np.sqrt(min(k.parentE)**2-k.M1_T**2)),float(np.sqrt(max(k.parentE)**2-k.M1_T**2))])


def run():
    return dict(results=[admission(n) for n in (96,144,216)])


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
