"""Positive temporal interpolation of elastic mobility and held balance probes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_balanced_elastic_incidence import compress_elastic,elastic_rhs
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel

MODES=('directed-linear','mobility-linear','mobility-log-hybrid','mobility-sqrt','mobility-log-amplitude')


def mobility(M):
    """Stable symmetric geometric mean of a positive directed incidence."""
    return np.sqrt(M)*np.sqrt(M.T)


def reconstruct(S,E,T):
    """Restore the exact temperature-dependent forward/backward ratio."""
    return S*np.exp((E[:,None]-E[None,:])/(2*T))


def interpolate(left,right,t,E,T,mode):
    if not 0.<=t<=1.:
        raise ValueError('Interpolation is limited to its anchored interval')
    if mode=='directed-linear':
        return (1-t)*left+t*right
    A,B=mobility(left),mobility(right)
    if mode=='mobility-linear':
        S=(1-t)*A+t*B
    elif mode=='mobility-sqrt':
        S=((1-t)*np.sqrt(A)+t*np.sqrt(B))**2
    elif mode=='mobility-log-amplitude':
        a,b=A.sum(),B.sum()
        if min(a,b)>0.:
            ampl=np.exp((1-t)*np.log(a)+t*np.log(b))
            S=ampl*((1-t)*A/a+t*B/b)
        else:
            S=(1-t)*A+t*B
    elif mode=='mobility-log-hybrid':
        common=(A>0)&(B>0)
        S=(1-t)*A+t*B
        # Entries on shared support stay positive; entering/exiting entries
        # are interpolated linearly, not replaced by an artificial floor.
        S[common]=np.exp((1-t)*np.log(A[common])+t*np.log(B[common]))
    else:
        raise ValueError(mode)
    return reconstruct(S,E,T)


def probe(eos,restart,n=128,order=22,cut=35.):
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact archived inputs')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    c=CombinedExpansion(sm,PositivePortal((17,44,32),tail=70.),168)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
    f=expit(e0-np.hypot(mchi,D0*q)/D0)
    p=D0*q*np.exp(-end)
    K=p*p/(np.hypot(mchi,p)+mchi)
    probeK=np.stack((K,K*expit(np.log(np.maximum(q,1e-200)/32.)/.18)),axis=1)
    def make(x):
        T,e,l=c.drift_chart([T0,e0,l0],x)
        H=hubble(sm.state(T)[0],c.bath([e,l])['rho'])
        E=np.hypot(mchi,D0*q*np.exp(-x))
        G=np.zeros((n+1,n+1))
        for m in leptons:
            for v,W in elastic_rows(T,np.exp(l),m,order,cut):
                G+=compress_elastic(v,W,E,T,True)
        return G*np.exp(3*x)/H,T,E
    cases=[]
    for center in (.125,.375,.5,.625,.875):
        m,T,E=make(end*center)
        gold=elastic_rhs(m,f)@probeK
        fe=expit(-E/T)
        for grid in (8,16,32,64):
            h=end/grid
            A=make(end*center-h/2)[0]
            B=make(end*center+h/2)[0]
            mode_data=[]
            for mode in MODES:
                M=interpolate(A,B,.5,E,T,mode)
                eq=float(np.sum(abs(elastic_rhs(M,fe)))/(fe@(M@(1-fe))))
                z=elastic_rhs(M,f)@probeK
                if mode!='directed-linear' and eq>1e-13:
                    raise ArithmeticError('Restored midpoint balance failed')
                mode_data.append(dict(mode=mode,equilibrium_relative_to_gross=eq,moment_relative_bias=(z/gold-1).tolist()))
            cases.append(dict(center=center,T=T,time_intervals=grid,modes=mode_data))
    return dict(scope='Held time interpolation probes only. Exact thermal equilibrium does not imply off-equilibrium source accuracy.',
                normalized_eos_sha256=EOS,restart_sha256=PIN,n=n,order=order,cut=cut,
                columns=['endpoint kinetic','smooth q>32 endpoint kinetic'],cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--n',type=int,default=128)
    p.add_argument('--order',type=int,default=22)
    p.add_argument('--cut',type=float,default=35.)
    print(json.dumps(probe(**vars(p.parse_args())),indent=2,allow_nan=False))
