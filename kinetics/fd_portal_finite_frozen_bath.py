"""Finite visible entropy and H response with frozen dark collision factors."""
import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from fd_portal_collisionless_hubble_weight import free_background
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi,redistrib
from fd_portal_pair_projection_core import project
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel


def recover_visible_temperature(sm,T,entropy_shift_density):
    target=sm.state(T)[2]+entropy_shift_density
    return brentq(lambda x:sm.state(x)[2]-target,T*.95,T*1.05,xtol=2e-15)


def run(eos,restart,n=128,segments=8,fine=False):
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact held-state inputs')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    orders,pc,nodes,eo,ec=((21,52,40),75.,192,28,42.) if fine else ((17,44,32),70.,168,22,35.)
    portal=PositivePortal(orders,tail=pc)
    bg=CombinedExpansion(sm,portal,nodes)
    D0=np.exp(l0)
    s0=sm.state(T0)[2]
    end=np.log(s0/sm.state(.0107)[2])/3
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))

    def mapq(E,x):
        return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(x)/D0

    def dark(E,x):
        return expit(e0-np.hypot(mchi,D0*mapq(E,x))/D0)

    def observ(E,x):
        qq=mapq(E,x)
        p=D0*qq*np.exp(-end)
        K=p*p/(np.hypot(mchi,p)+mchi)
        return np.stack((np.ones_like(E),K,K*expit(np.log(np.maximum(qq,1e-200)/32)/.18)),axis=-1)

    @lru_cache(maxsize=256)
    def bgat(x):
        T,_,l=bg.drift_chart([T0,e0,l0],x)
        return T,np.exp(l),free_background(x,D0,e0,168,96.)[1],sm.state(T)

    def local(x,T,D,H):
        piv=np.hypot(mchi,D0*q*np.exp(-x))
        def depo(E,w):
            ok,ks,us=project(E,piv)
            ans=np.zeros_like(q)
            for k,u in zip(ks,us,strict=True):
                ans+=np.bincount(k.ravel(),weights=(w*u*ok).ravel(),minlength=len(q))
            return ans
        ea,eb,U,R=event_arrays(portal,T,D)
        f,g=dark(ea,x),dark(eb,x)
        keep=(ea<=piv[-1])&(eb<=piv[-1])
        w=(U*(1-f)*(1-g)-R*f*g)*keep
        jout=depo(ea,w)+depo(eb,w)
        obs=w@(observ(ea,x)+observ(eb,x))
        for m in leptons:
            for E,W in elastic_rows(T,D,m,eo,ec):
                h=dark(E,x)
                keep=E<=piv[-1]
                z=redistrib(W*h[:,:,None]*(1-h[:,None,:])*(keep[:,:,None]&keep[:,None,:]))
                jout+=depo(E,z)
                obs+=np.einsum('ij,ijk->k',z,observ(E,x))
        scale=np.exp(3*x)/H
        return jout*scale,obs*scale,(jout@piv)*scale

    @lru_cache(maxsize=256)
    def frozen(x):
        T,D,r,b=bgat(x)
        return local(x,T,D,hubble(b[0],r))

    def rhs(x,y,lam,feedback):
        T0,D,r,vis=bgat(x)
        if feedback:
            ent=y[n+1]
            T=recover_visible_temperature(sm,T0,ent*np.exp(-3*x))
            e=np.hypot(mchi,D0*q*np.exp(-x))
            vh=sm.state(T)
            H=hubble(vh[0],r+np.exp(-3*x)*(y[:n+1]@e))
            j,o,Q=local(x,T,D,H)
            Ws=3*np.exp(3*x)*(vh[1]-vis[1])
            Wd=y[:n+1]@((D0*q*np.exp(-x))**2/e)
        else:
            T=T0; j,o,Q=frozen(x)
            Ws=Wd=0.
        return np.r_[lam*j,-lam*Q/T,lam*o,Ws,Wd,lam*Q]

    def trajectory(lam,feedback):
        y=np.zeros(n+8)
        x=np.linspace(0,end,segments+1)
        for a,b in zip(x[:-1],x[1:],strict=True):
            h=b-a
            y1=y+h*rhs(a,y,lam,feedback)
            y2=.75*y+.25*(y1+h*rhs(b,y1,lam,feedback))
            y=y/3+2*(y2+h*rhs((a+b)/2,y2,lam,feedback))/3
        T,D,r,vis=bgat(end)
        if feedback:
            S=y[n+1]
            T1=recover_visible_temperature(sm,T,S*np.exp(-3*end))
            U_s=np.exp(3*end)*(sm.state(T1)[0]-vis[0])
            U_d=y[:n+1]@np.hypot(mchi,D0*q*np.exp(-end))
            error=np.array([(U_s+y[-3]+y[-1])/y[-1],(U_d+y[-2]-y[-1])/y[-1]])
        else:
            error=np.zeros(2)
            T1=T
        return y[n+2:n+5],error.tolist(),T1/T-1
    base,_,_=trajectory(1.,False)
    all_=[trajectory(x,True) for x in (1.,2.,4.)]
    diff=np.stack([(z-x*base)/(x*x*base) for x,(z,_,__) in zip((1.,2.,4.),all_,strict=True)])
    return dict(scope='Finite exact visible entropy inversion and Friedmann time conversion with deliberately frozen dark collision occupation.',
                eos_sha256=EOS,restart_sha256=PIN,segments=segments,radial=n,pair_orders=list(orders),elastic_order=eo,
                multipliers=[1,2,4],columns=['number','endpoint kinetic','smooth q>32 endpoint kinetic'],
                relative_response_over_rate_squared=diff.tolist(),
                endpoint_visible_relative_temperature_change=[t for _,__,t in all_],
                energy_closure_relative_to_transferred_heat=[e for _,e,__ in all_] )


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--n',type=int,default=256)
    p.add_argument('--segments',type=int,default=16)
    p.add_argument('--fine',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
