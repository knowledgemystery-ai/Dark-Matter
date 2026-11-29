"""Reweight late unprojected rates using alternative collisionless dark Hubble backgrounds."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_number_heat_state_reference import evaluate,quad
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_fixed_chart_pair_feedback import GAUSS
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi,redistrib
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import C,StandardModel


def free_background(dx,D0,eta,n=168,qmax=75.):
    u,w=quad(n)
    y=(1+u)*np.sqrt(qmax)/2
    po=D0*y*y
    p=po*np.exp(-dx)
    E=np.hypot(mchi,p)
    f=expit(eta-np.hypot(mchi,po)/D0)
    W=2*D0**3/np.pi**2*w*np.sqrt(qmax)*y**5*np.exp(-3*dx)*f
    n=W.sum(); rho=W@E; P=W@(p*p/(3*E))
    ph=C*D0**4*np.exp(-4*dx)
    return n,rho+ph,P+ph/3,rho,ph



def run(eos,restart,segments=24,fine=False):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(restart.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Require exact restart and EOS')
    x0,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    po,pc,nodes,eo,ec=((21,52,40),75.,192,28,42.) if fine else ((17,44,32),70.,168,22,35.)
    p=PositivePortal(po,tail=pc)
    c=CombinedExpansion(sm,p,nodes)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    n0=evaluate(.9,0.,nodes=168)['n']
    norm=np.exp(3*x0)/n0
    def qp(E,x):
        return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(x)/D0
    def f(E,x):
        return expit(e0-np.hypot(mchi,D0*qp(E,x))/D0)
    def background(dx):
        T,e,l=c.drift_chart([T0,e0,l0],dx)
        D=np.exp(l)
        vis=sm.state(T)[0]
        dark=c.bath([e,l])
        dark_phi=C*D**4
        free=free_background(dx,D0,e0,192,96.)
        old=np.array(free_background(dx,D0,e0,112,75.))
        moment_error=float(np.max(abs(old/np.asarray(free)-1)))
        centers=[dark['rho'],dark_phi+free[3],dark['rho']-dark_phi+free[4],free[1]]
        rel=np.array([hubble(vis,y)/hubble(vis,centers[0])-1 for y in centers])
        eps=1e-5
        deriv=(free_background(dx+eps,D0,e0,192,96.)[1]-free_background(dx-eps,D0,e0,192,96.)[1])/(2*eps)
        cont=abs(deriv+3*(free[1]+free[2]))/(3*(free[1]+free[2]))
        if max(moment_error,cont,abs(free[0]/dark['n']-1))>1e-8:
            raise ArithmeticError('Collisionless background moment, continuity or count check')
        return T,D,np.exp(3*dx)/hubble(vis,centers[0]),rel,dict(
          dx=dx,T=T,dark_density_per_background=centers,
          dark_number_residual=free[0]/dark['n']-1,dark_free_continuity_error=cont,
          independent_free_moments_relative_error=moment_error,H_over_common_minus_one=rel.tolist())

    def obs(a,b,x):
        qa,qb=qp(a,x),qp(b,x)
        pa,pb=D0*qa*np.exp(-end),D0*qb*np.exp(-end)
        ka=pa*pa/(np.hypot(mchi,pa)+mchi)
        kb=pb*pb/(np.hypot(mchi,pb)+mchi)
        w=lambda u:expit(np.log(np.maximum(u,1e-200)/32)/.18)
        return np.stack((np.full_like(pa,2.),ka+kb,ka*w(qa)+kb*w(qb)),axis=1)
    def m(T,D,x):
        a,b,F,I=event_arrays(p,T,D)
        fa,fb=f(a,x),f(b,x)
        F,I=F*(1-fa)*(1-fb),I*fa*fb
        z=(F-I)@obs(a,b,x)
        elastic=np.zeros(3)
        for ml in leptons:
            for e,W in elastic_rows(T,D,ml,eo,ec):
                h=f(e,x)
                WT=W*h[:,:,None]*(1-h[:,None,:])
                ps=D0*qp(e,x)*np.exp(-end)
                K=ps*ps/(np.hypot(mchi,ps)+mchi)
                G=K*expit(np.log(np.maximum(qp(e,x),1e-200)/32)/.18)
                r=redistrib(WT)
                elastic[1:]+=np.array([np.sum(r*K),np.sum(r*G)])
        return np.stack((z,elastic))
    x=np.linspace(0.,end,segments+1)
    z=np.zeros((4,2,3))
    shifts=np.zeros_like(z)
    checks=[]
    for a,b in zip(x[:-1],x[1:],strict=True):
        for t in GAUSS:
            dx=a+(b-a)*t
            T,D,fac,rel,rec=background(dx)
            Q=m(T,D,dx)
            coef=(b-a)*fac/2
            z+=coef*Q/(1+rel[:,None,None])
            shifts+=coef*Q*(-rel[:,None,None]/(1+rel[:,None,None]))
            checks.append(rec)
    relative=shifts.sum(axis=1)/z[0].sum(axis=0)
    if np.max(abs(z-z[0]-shifts))/np.max(abs(z[0]))>5e-13:
        raise ArithmeticError('Independent direct H weighting and relative differences')
    return dict(scope='Fixed visible and dark-occupation chart; only Hubble background replaced. Not a live bath or a heat-driven Hubble tangent.',
        eos_sha256=EOS,restart_sha256=PIN,segments=segments,pair_orders=list(po),elastic_order=eo,
        models=['common bath','free fermion only','free scalar only','both free'],
        moments=['number','endpoint kinetic','smooth q>32 endpoint kinetic'],
        endpoint=background(end)[-1],checks=checks,
        first_order_per_original_count=(z*norm).tolist(),
        shift_per_original_count=(shifts*norm).tolist(),
        shift_over_combined_linear=relative.tolist(),
        nonadditive_cross_over_combined_linear=(relative[3]-relative[1]-relative[2]).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--segments',type=int,default=24)
    p.add_argument('--fine',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
