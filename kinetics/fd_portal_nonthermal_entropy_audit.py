"""Audit event, mesh and evolving entropy for the finite late bath control."""
import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit,xlogy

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


def pair_event_entropy(net,affinity_a,affinity_b):
    return -net*(affinity_a+affinity_b)


def elastic_event_entropy(directed,affinity):
    reverse=directed.swapaxes(-1,-2)
    affinity_difference=affinity[..., :,None]-affinity[..., None,:]
    return (directed-reverse)*affinity_difference/2


def run(eos,restart,n=128,segments=8,fine=False):
    if min(n,segments)<2:
        raise ValueError('Require at least two radial and time intervals')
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
    edge=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    volume=2*D0**3/(3*np.pi**2)*np.diff(edge**3)
    base_occ=expit(e0-np.hypot(mchi,D0*q)/D0)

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

    min_pair=0.; min_elastic=0.; max_elastic_ledger=0.; max_directed=0.
    def local(x,T,D,H,profile=None):
        nonlocal min_pair,min_elastic,max_elastic_ledger,max_directed
        piv=np.hypot(mchi,D0*q*np.exp(-x))
        def depo(E,w):
            ok,ks,us=project(E,piv)
            ans=np.zeros_like(q)
            for k,u in zip(ks,us,strict=True):
                ans+=np.bincount(k.ravel(),weights=(w*u*ok).ravel(),minlength=len(q))
            return ans
        def actual(E):
            qv=mapq(E,x)
            f=dark(E,x)
            if profile is not None:
                f+=np.interp(qv.ravel(),q,profile).reshape(E.shape)
            if np.any((qv<=q[-1])&((f<0.)|(f>1.))):
                raise ArithmeticError('Actual Pauli factor outside [0,1]')
            return f
        ea,eb,U,R=event_arrays(portal,T,D)
        f,g=actual(ea),actual(eb)
        keep=(ea<=piv[-1])&(eb<=piv[-1])
        w=(U*(1-f)*(1-g)-R*f*g)*keep
        jout=depo(ea,w)+depo(eb,w)
        obs=w@(observ(ea,x)+observ(eb,x))
        source=abs(w@(ea+eb))
        direct=w@(ea+eb)
        def aff(F,E):
            safe=np.where(E<=piv[-1],F,.5)
            if np.any((safe<=0)|(safe>=1)):
                raise ArithmeticError('Entropy audit requires interior occupations')
            return np.log(safe)-np.log1p(-safe)+E/T
        sp=pair_event_entropy(w,aff(f,ea),aff(g,eb))
        Se=sp.sum()
        min_pair=min(min_pair,float(sp.min()/max(abs(sp).sum(),1e-290)))
        for m in leptons:
            for E,W in elastic_rows(T,D,m,eo,ec):
                h=actual(E)
                keep=E<=piv[-1]
                raw=W*h[:,:,None]*(1-h[:,None,:])*(keep[:,:,None]&keep[:,None,:])
                z=redistrib(raw)
                jout+=depo(E,z)
                obs+=np.einsum('ij,ijk->k',z,observ(E,x))
                zeta=aff(h,E)
                pairwise=elastic_event_entropy(raw,zeta)
                sL=-np.sum(z*zeta)
                weight=max(abs(pairwise).sum(),1e-290)
                min_elastic=min(min_elastic,float(pairwise.min()/weight))
                delta=abs(sL-pairwise.sum())
                max_elastic_ledger=max(max_elastic_ledger,float(delta/weight))
                # The tiny per-block entropy can result from cancellation;
                # also normalize by the absolute directed-affinity activity.
                full=np.sum(raw*(abs(zeta[:,:,None])+abs(zeta[:,None,:])))
                max_directed=max(max_directed,float(delta/max(full,1e-290)))
                Se+=sL
                v=np.sum(z*E)
                direct+=v
                source+=abs(v)
        if abs(jout@piv-direct)>8e-13*max(source,1e-290):
            raise ArithmeticError('Direct collision heat does not match projected energy')
        scale=np.exp(3*x)/H
        grid=base_occ if profile is None else base_occ+profile
        Sg=-jout@aff(grid,piv)
        return jout*scale,obs*scale,(jout@piv)*scale,np.array([Sg,Se])*scale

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
            profile=y[:n+1]/volume
            f=base_occ+profile
            if np.any((f<0.)|(f>1.)):
                raise ArithmeticError('Grid occupation outside [0,1]')
            j,o,Q,S=local(x,T,D,H,profile)
            Ws=3*np.exp(3*x)*(vh[1]-vis[1])
            Wd=y[:n+1]@((D0*q*np.exp(-x))**2/e)
        else:
            T=T0; j,o,Q,S=frozen(x)
            Ws=Wd=0.
        return np.r_[lam*j,-lam*Q/T,lam*o,Ws,Wd,lam*Q,lam*S]

    def trajectory(lam,feedback):
        y=np.zeros(n+10)
        minimum=1.; maximum=0.; ndef=0.; min_grid=1.; min_event=1.
        x=np.linspace(0,end,segments+1)
        for a,b in zip(x[:-1],x[1:],strict=True):
            h=b-a
            A=rhs(a,y,lam,feedback)
            y1=y+h*A
            B=rhs(b,y1,lam,feedback)
            y2=.75*y+.25*(y1+h*B)
            D=rhs((a+b)/2,y2,lam,feedback)
            y=y/3+2*(y2+h*D)/3
            for v in (A,B,D):
                g,e=v[-2:]
                min_grid=min(min_grid,float(g/max(abs(e),1e-290)))
                min_event=min(min_event,float(np.sign(e)))
            if feedback:
                f=base_occ+y[:n+1]/volume
                if np.any((f<0.)|(f>1.)):
                    raise ArithmeticError('Accepted grid occupation outside [0,1]')
                minimum=min(minimum,float(f.min()))
                maximum=max(maximum,float(f.max()))
                ndef=max(ndef,float(abs(y[:n+1].sum()/y[n+2]-1.)))
        T,D,r,vis=bgat(end)
        if feedback:
            S=y[n+1]
            T1=recover_visible_temperature(sm,T,S*np.exp(-3*end))
            U_s=np.exp(3*end)*(sm.state(T1)[0]-vis[0])
            U_d=y[:n+1]@np.hypot(mchi,D0*q*np.exp(-end))
            error=np.array([(U_s+y[-5]+y[-3])/y[-3],(U_d+y[-4]-y[-3])/y[-3]])
        else:
            error=np.zeros(2)
            T1=T
        def sh(f):
            return -xlogy(f,f)-xlogy(1-f,1-f)
        final=base_occ+y[:n+1]/volume
        exact=y[n+1]+volume@(sh(final)-sh(base_occ))
        return dict(energy_closure=error.tolist(),integrated_grid_comoving_entropy=y[-2],
                    integrated_exact_event_comoving_entropy=y[-1],
                    cumulative_visible_plus_dark_entropy_coherent=exact,
                    relative_entropy_step_ledger=exact/y[-2]-1,
                    grid_vs_event_integrated_entropy_relative=y[-2]/y[-1]-1,
                    min_grid_entropy_source_per_absolute_event=min_grid,min_event_entropy_sign=min_event)

    stats=trajectory(1.,True)
    if min(min_pair,min_elastic)<-2e-13 or max_directed>2e-13 or max_elastic_ledger>1e-6:
        raise ArithmeticError(('Event entropy or elastic entropy ledger failed', min_pair,min_elastic,max_elastic_ledger))
    return dict(scope='Finite late vacuum bath control with free scalar; difference between event, mesh and state entropy ledgers.',
                radial=n,segments=segments,pair_orders=list(orders),elastic_order=eo,
                minimum_pair_event_relative=min_pair,minimum_elastic_event_relative=min_elastic,
                maximum_independent_elastic_event_ledger_relative=max_elastic_ledger,
                independent_elastic_ledger_error_over_absolute_directed_affinity=max_directed,rate_one=stats)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--n',type=int,default=256)
    p.add_argument('--segments',type=int,default=16)
    p.add_argument('--fine',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
