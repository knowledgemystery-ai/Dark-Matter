"""Diagnostic only: can both reference counts and warm energy be matched positively?"""
from itertools import combinations
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_reference_matched_pair_incidence import odds_bracket
from fd_portal_pair_warm_hull import solve
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi


def constrained_corners(r,g,target,product):
    """Extrema of a linear moment on the four-corner probability slice."""
    n=r.shape[1]
    low=np.sum(g*product,axis=0)
    high=low.copy()
    L=product.copy()
    H=product.copy()
    for j in range(4):
        for cols,moment,improved in ((L,low,g[j]<low),(H,high,g[j]>high)):
            hit=(r[j]==1.)&improved
            moment[hit]=g[j,hit]
            cols[:,hit]=0.
            cols[j,hit]=1.
    for a,b in combinations(range(4),2):
        d=r[b]-r[a]
        v=np.divide(1-r[a],d,where=(d!=0),out=np.full(n,-1.))
        valid=(v>=0.)&(v<=1.)
        v=np.clip(v,0.,1.)
        x=(1-v)*g[a]+v*g[b]
        for cols,moment,which in ((L,low,x<low),(H,high,x>high)):
            chosen=which&valid
            moment[chosen]=x[chosen]
            cols[:,chosen]=0.
            cols[a,chosen]=1-v[chosen]
            cols[b,chosen]=v[chosen]
    w=np.divide(target-low,high-low,where=high>low,out=np.zeros(n))
    t=np.clip(w,0.,1.)
    out=(1-t)*L+t*H
    return out,low,high


def run(eos,restart,n=512,fine=False):
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact archived inputs')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    orders,cut,nodes=((21,52,40),75.,192) if fine else ((17,44,32),70.,168)
    portal=PositivePortal(orders,tail=cut)
    c=CombinedExpansion(sm,portal,nodes)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    qs=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
    out=[]
    for dx in (0.,end/2,end):
        T,_,l=c.drift_chart([T0,e0,l0],dx)
        grid=np.hypot(mchi,D0*qs*np.exp(-dx))
        a,b,U,R=event_arrays(portal,T,np.exp(l))
        def q(E):
            return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(dx)/D0
        def log(E):
            return e0-np.hypot(mchi,D0*q(E))/D0
        def all_g(q):
            p=D0*q*np.exp(-end)
            K=p*p/(np.hypot(mchi,p)+mchi)
            w=expit(np.log(np.maximum(q,1e-200)/32)/.18)
            return np.stack((K,K*w))
        ka,i,w,la=odds_bracket(a,grid,log,T)
        kb,j,v,lb=odds_bracket(b,grid,log,T)
        keep=ka&kb
        U=U[keep]; R=R[keep]
        a=a[keep]; b=b[keep]
        i,j=(tuple(t[keep] for t in s) for s in (i,j))
        w,v=(tuple(t[keep] for t in s) for s in (w,v))
        r0=la[keep]+lb[keep]
        coeff=np.array([w0*v0 for w0 in w for v0 in v])
        lg=log(grid)+grid/T
        cols=np.array([lg[ii]+lg[jj] for ii in i for jj in j])
        rho=np.exp(cols-r0)
        gp=all_g(qs)
        corners=np.array([gp[:,ii]+gp[:,jj] for ii in i for jj in j]).transpose(1,0,2)
        target=all_g(q(a))+all_g(q(b))
        raw=U*expit(-log(a))*expit(-log(b))
        rev=R*expit(log(a))*expit(log(b))
        direct=np.stack((target@raw,target@rev))
        receipts={}
        entropy_or=(raw*np.expm1(r0))@r0
        Aphi=(np.expm1(cols)*cols)
        for choice in ('product','forward-only','two-equal','two-inverse-quarter','two-inverse-four'):
            tolerances=None
            if choice=='product':
                vsel=coeff
                feasible=None
            elif choice=='forward-only':
                vsel,L,H=constrained_corners(rho,corners[1],target[1],coeff)
                valid=(target[1]>=L-2e-15)&(target[1]<=H+2e-15)
                feasible=[float(raw[valid].sum()/raw.sum()),
                          float((raw[valid]*target[1,valid]).sum()/(raw*target[1]).sum())]
            else:
                scale=np.maximum(target[1],1e-250)
                v={'two-equal':1.,'two-inverse-quarter':.25,'two-inverse-four':4.}[choice]
                vsel,valid=solve(rho,corners[1]/scale,coeff,v)
                if choice=='two-equal':
                    x=corners[1]/scale
                    err=np.hypot(np.sum(vsel*x,axis=0)-1,np.sum(vsel*x*rho,axis=0)-1)
                    weight=raw*target[1]
                    tolerances={str(e):float(weight[err<=e].sum()/weight.sum()) for e in (1e-10,1e-8,1e-6,1e-4,1e-3)}
                feasible=[float(raw[valid].sum()/raw.sum()),
                          float((raw[valid]*target[1,valid]).sum()/(raw*target[1]).sum())]
            if np.max(abs(vsel.sum(axis=0)-1))>3e-14 or np.max(abs(np.sum(vsel*rho,axis=0)-1))>3e-12 or np.min(vsel)<0:
                raise ArithmeticError('Positive corners fail mass or inverse count matching')
            rates=np.stack((np.sum(corners*vsel,axis=1)@raw,
                            np.sum(corners*vsel*rho,axis=1)@rev))
            error=(rates/direct-1).tolist()
            leakage=((abs(np.sum(corners*vsel,axis=1)-target)@raw)/(target@raw)).tolist()
            entropy_change=(np.sum(vsel*Aphi,axis=0)@raw)/entropy_or-1.
            if entropy_change < -2e-12:
                raise ArithmeticError('Jensen entropy sign failed')
            receipts[choice]=dict(forward_inverse_relative_kinetic_moment_bias=error,
                                  absolute_forward_displacement_per_moment=leakage,
                                  reference_entropy_excess_relative=float(entropy_change),
                                  feasible_forward_event_and_moment_weight=feasible,
                                  closest_relative_euclidean_tolerance_cdf=tolerances)
        out.append(dict(T=T,n=n,receipt=receipts))
    return dict(scope='Held simultaneous warm-moment feasibility with two exact gross counts; not a live solver.',
                event_orders=list(orders),eos_sha256=EOS,restart_sha256=PIN,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--n',type=int,default=512)
    p.add_argument('--fine',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
