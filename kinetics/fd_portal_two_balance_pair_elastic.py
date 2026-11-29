"""Finite pair and elastic occupation with two restored detailed balances."""
import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expit

from fd_number_heat_state_reference import evaluate
from fd_portal_balanced_elastic_incidence import compress_elastic,elastic_rhs,entropy
from fd_portal_balanced_pair_incidence import remap,parts,entropy as pair_entropy
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_fixed_chart_pair_feedback import LAM,value
from fd_portal_elastic_mobility_time import MODES,interpolate
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi
from fd_portal_pair_incidence import compress
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_tabulated_entropy_split_expansion import hubble
from fd_portal_time_balanced_pair_elastic import elastic_polynomial
from sm_dark_entropy_exchange_reference import StandardModel


MIX_PIN="9afcfe7e80a74cb627d5abf629553ccd4518614adeb3d7a4104fe2b4ea681307"


def pair_at_interpolated_time(left,right,t,E,T):
    """Log-interpolate pair mobility amplitude, mix normalized shape, restore affinities."""
    if not 0.<=t<=1.:
        raise ValueError('Interpolation is limited to the anchors')
    A=np.sqrt(left[0])*np.sqrt(left[1])
    B=np.sqrt(right[0])*np.sqrt(right[1])
    u,v=A.sum(),B.sum()
    if min(u,v)>0.:
        W=np.exp((1-t)*np.log(u)+t*np.log(v))*((1-t)*A/u+t*B/v)
    else:
        W=(1-t)*A+t*B
    X=np.exp((E[:,None]+E[None,:])/(2*T))
    return W/X,W*X


def run(eos,restart,mixed,radial=128,segments=16,order=22,cut=35.,
        mode='mobility-log-amplitude',ssp_steps=4,pair_mobility='original-mean'):
    for p,h in ((eos,EOS),(restart,PIN),(mixed,MIX_PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact archived inputs')
    x0,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    portal=PositivePortal((17,44,32),tail=70.)
    c=CombinedExpansion(sm,portal,168)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    norm=np.exp(3*x0)/evaluate(.9,0.,nodes=168)["n"]
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),radial+1))
    f=expit(e0-np.hypot(mchi,D0*q)/D0)
    edges=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    V=2*D0**3/(3*np.pi**2)*np.diff(edges**3)
    s0=sm.state(T0)[2]
    @lru_cache(maxsize=512)
    def therm(x):
        T=brentq(lambda t:sm.state(t)[2]/s0-np.exp(-3*x),.01069,T0*1.0001,xtol=4e-15)
        return T,np.hypot(mchi,D0*q*np.exp(-x))

    def make(x):
        T,e,l=c.drift_chart([T0,e0,l0],x)
        H=hubble(sm.state(T)[0],c.bath([e,l])['rho'])
        p=np.hypot(mchi,D0*q*np.exp(-x))
        events=event_arrays(portal,T,np.exp(l))
        if pair_mobility=='original-mean':
            F,R=remap(p,*events,T)
        elif pair_mobility=='projected-mean':
            F,R=compress(p,*events)[:2]
        else:
            raise ValueError(pair_mobility)
        G=np.zeros_like(R)
        for m in leptons:
            for E,W in elastic_rows(T,np.exp(l),m,order,cut):
                G+=compress_elastic(E,W,p,T,True)
        return np.stack((F,R,G))*np.exp(3*x)/H
    def b(M,d):
        p=value(M[:2],f,V,d)
        e=elastic_polynomial(M[2],f,V,d)
        return tuple(x+y for x,y in zip(p,e,strict=True))
    def rhs(M,Z):
        S,J,Q=b(M,Z[[0,2,3,4,5]])
        return np.vstack((S,J[0],LAM[:,None]*(S+J[1:]+Q[1:])))
    def nodes(a,h,left,right,t):
        T,E=therm(a+h*t)
        G=interpolate(left[2],right[2],t,E,T,mode)
        F,R=pair_at_interpolated_time(left,right,t,E,T)
        return np.stack((F,R,G)),T,E
    Y=np.zeros((6,len(q))); Z=Y.copy()
    max_gate=0.; max_eq=0.; max_count=0.; max_ledger=0.; min_entropy=1.; max_pair_eq=0.; min_pair_entropy=1.; pair_entropy_ledger=0.
    x=np.linspace(0.,end,segments+1)
    left=make(0.)
    for a,k in zip(x[:-1],x[1:],strict=True):
        h=k-a; right=make(k)
        def fun(t,y):
            return rhs(nodes(a,h,left,right,(t-a)/h)[0],y.reshape(Y.shape)).ravel()
        sol=solve_ivp(fun,(a,k),Y.ravel(),method='DOP853',rtol=1e-10,atol=3e-24)
        if not sol.success:
            raise ArithmeticError(sol.message)
        Y=sol.y[:,-1].reshape(Y.shape)
        def kick(W,t):
            nonlocal max_gate
            M,_,_=nodes(a,h,left,right,t)
            u=f+W[2:]
            if np.any((u<0)|(u>1)):
                raise ArithmeticError('SSP occupation outside Pauli interval')
            A=(1-u)@M[0]+u@M[2]
            B=u@M[1]+(1-u)@M[2].T
            dt=h/ssp_steps
            gate=float(np.max(LAM[:,None]*dt*(A+B)/V))
            if gate>1:
                raise ArithmeticError('Euler convex Pauli gate failed')
            max_gate=max(max_gate,gate)
            return W+dt*rhs(M,W)
        for j in range(ssp_steps):
            d1=kick(Z,j/ssp_steps)
            d2=.75*Z+.25*kick(d1,(j+1)/ssp_steps)
            Z=Z/3+2*kick(d2,(j+.5)/ssp_steps)/3
        if np.any((f+Y[2:]<0)|(f+Y[2:]>1)|(f+Z[2:]<0)|(f+Z[2:]>1)):
            raise ArithmeticError('Accepted occupation outside Pauli interval')
        M,T,E=nodes(a,h,left,right,.5)
        G=M[2]; fe=expit(-E/T)
        eq=np.sum(abs(elastic_rhs(G,fe)))/(fe@(G@(1-fe)))
        max_eq=max(max_eq,float(eq))
        et=parts(M[0],M[1],fe)
        max_pair_eq=max(max_pair_eq,float(np.sum(abs(et[0]-et[1]))/et.sum()))
        ft=f+Y[2]
        p0,p1,pm=pair_entropy(M[0],M[1],ft,E,T)
        pa=parts(M[0],M[1],ft).sum()
        min_pair_entropy=min(min_pair_entropy,pm/pa)
        pair_entropy_ledger=max(pair_entropy_ledger,abs(p0-p1)/pa)
        if min_pair_entropy < -2e-13 or pair_entropy_ledger>2e-13:
            raise ArithmeticError('Pair entropy ledger on sampled midpoint failed')
        d0,d1,m0,act=entropy(G,ft,E,T)
        max_count=max(max_count,float(abs(elastic_rhs(G,ft).sum())/act))
        max_ledger=max(max_ledger,abs(d0-d1)/act)
        min_entropy=min(min_entropy,m0/act)
        left=right
    if mode!='directed-linear' and (max_eq>1e-13 or min_entropy < -2e-13):
        raise ArithmeticError('Time-local detailed balance or entropy sign failed')
    if max_pair_eq>1e-13:
        raise ArithmeticError('Time-local pair fixed point failed')
    p=D0*q*np.exp(-end)
    k=p*p/(np.hypot(mchi,p)+mchi)
    W=np.stack((V,V*k,V*k*windows(q)[:,-1]),axis=1)*norm
    L=Y[0]@W
    J=Y[1]@W
    finite=(Y[2:]-LAM[:,None]*Y[0])@W
    independent=(Z[2:]-LAM[:,None]*Z[0])@W
    m=json.loads(mixed.read_bytes())['cases']['audit']
    direct=np.array(m['tangent_per_original_count']).sum(axis=(0,1))
    first=np.array(m['first_order_per_original_count']).sum(axis=0)
    return dict(scope='Prescribed expansion, all finite pair and elastic Pauli factors; no bath feedback.',
                radial=radial,segments=segments,elastic_order=order,cut=cut,mode=mode,ssp_steps=ssp_steps,
                pair_mobility=pair_mobility,
                core_linear=L.tolist(),core_tangent=J.tolist(),core_finite_remainders=finite.tolist(),
                physical_rate_feedback_over_same_linear=(finite[0]/L).tolist(),
                tangent_relative_to_direct_archive=(J/direct-1).tolist(),
                linear_relative_to_direct_archive=(L/first-1).tolist(),
                rate_doubling_ratios=(finite[1:]/finite[:-1]).tolist(),
                max_ssp_relative_feedback_difference=float(np.max(abs(independent/finite-1))),
                midpoint_pair_equilibrium_per_gross=max_pair_eq,
                minimum_pair_entropy_term_per_gross=min_pair_entropy,
                pair_entropy_ledger_error_per_gross=pair_entropy_ledger,
                max_pauli_forward_gate=max_gate,max_elastic_thermal_balance_per_activity=max_eq,
                max_elastic_number_defect_per_activity=max_count,entropy_ledger_disagreement_per_activity=max_ledger,
                minimum_elastic_symmetrized_entropy_term_per_activity=min_entropy)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('eos','restart','mixed'):
        p.add_argument(k,type=Path)
    p.add_argument('--radial',type=int,default=128)
    p.add_argument('--segments',type=int,default=16)
    p.add_argument('--order',type=int,default=22)
    p.add_argument('--cut',type=float,default=35.)
    p.add_argument('--mode',choices=MODES,default='mobility-log-amplitude')
    p.add_argument('--ssp-steps',type=int,default=4)
    p.add_argument('--pair-mobility',choices=('original-mean','projected-mean'),default='original-mean')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
