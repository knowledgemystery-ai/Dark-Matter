"""Compare a redshifted collisionless fermion with a moment-matched FD replacement."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate,quad
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal,rule,leptons
from fd_portal_qcd_window_switch_off import EOS
from sm_dark_entropy_exchange_reference import C,StandardModel
from timelike_portal_onsager_coverage_reference import mchi

PIN='0daa7f9522725b4c4d23cfd4ef386b51d71d35a85bf1f6ffb164b054e9343f8a'


def phase(p,Ts,Tgeom,occ):
    E,q,k,W,vi=p.geometry(max(Ts,Tgeom))
    u,w=rule(p.orders[2]);u=(u+1)/2;w=w/2
    w2=w*(3*u*u-1)/2
    angle=k[:,:,None]*np.sqrt(vi)[:,None,None]*u/(2)
    f0=occ(q[:,:,None]/2-angle)
    f1=occ(q[:,:,None]/2+angle)
    o=f0*f1
    a=(1-f0)*(1-f1)
    moments=((a@w,a@w2),(o@w,o@w2))
    out=np.zeros((2,2))
    for m in leptons:
        use=E>2*m; fv=1-4*m*m/E[use]**2
        s=k[use,:,None]*np.sqrt(fv)[:,None,None]*u/2
        aa=(q[use,:,None]/2-s)/Ts
        bb=(q[use,:,None]/2+s)/Ts
        la,lb=(expit(-aa)*expit(-bb)),(expit(aa)*expit(bb))
        v=vi[use]
        spin=((2/3)*v*fv/(3-v-fv+v*fv/3))[:,None]
        coef=W[use]*((1+2*m*m/E[use]**2)*np.sqrt(fv))[:,None]
        for i,(g,(d0,d2)) in enumerate(zip((la,lb),moments,strict=True)):
            z=coef*(d0[use]*(g@w)+spin*d2[use]*(g@w2))
            if np.min(z)<0.:
                raise ArithmeticError('Each directed event weight must be nonnegative')
            out[i]+=np.array([z.sum(),(z*q[use]).sum()])
    return out


def run(eos,reference):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(reference.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Exact live post-transition state and EOS required')
    x0,T,e0,l0,*_=json.loads(reference.read_bytes())['live'][-1]
    D0=np.exp(l0)
    sm=StandardModel(eos)
    step=CombinedExpansion(sm,PositivePortal((17,44,32)),168)
    xmax=np.log(sm.state(T)[2]/sm.state(.0107)[2])/3.
    chart=np.array([step.drift_chart(np.array([T,e0,l0]),u) for u in np.linspace(0.,xmax,13)])
    rows=[]
    for which in (False,True):
        p=PositivePortal((17,44,32) if which else (13,36,26),tail=70. if which else 65.)
        nodes=168 if which else 112
        z,w=quad(nodes)
        g=(1+z)*np.sqrt(75.)/2
        y=g*g
        p0=D0*y
        initial_energy=np.hypot(p0,mchi)
        a=initial_energy/D0-e0
        f=expit(-a)
        measure=2*D0**3/np.pi**2*w*np.sqrt(75.)*g*y*y
        S0=measure@(f*np.logaddexp(0,a)+expit(a)*np.logaddexp(0,-a))
        N0=measure@f
        c=[]
        for t,(Ts,eta_c,ln_Dc) in zip(np.linspace(0.,xmax,13),chart,strict=True):
            B=np.exp(-t)
            p_x=p0*B
            E_x=np.hypot(p_x,mchi)
            n=N0*B**3
            k=B**3*(measure@(f*p_x*p_x/(E_x+mchi)))
            P=B**3*(measure@(f*p_x*p_x/(3*E_x)))
            def fd_state(u):
                e,l=u
                D=np.exp(l)
                b=evaluate(D,e,nodes=nodes)
                return b['n'],b['rho']-C*D**4-mchi*b['n'],b['pressure']-C*D**4/3,b['entropy']-4*C*D**3/3
            def form(u):
                a,b,*_=fd_state(u)
                return np.array([a/n-1.,b/k-1.])
            v=root(form,[eta_c,ln_Dc],tol=1e-12).x
            if max(abs(form(v)))>2e-12:
                raise ArithmeticError('Fermion number and kinetic energy moment match failed')
            e,l=v
            D=np.exp(l)
            def frozen(E):
                q2=np.maximum(E*E-mchi*mchi,0.)
                return expit(e0-np.sqrt(mchi*mchi+q2*(1/B)**2)/D0)
            def fitted(E):
                return expit(e-E/D)
            raw=phase(p,Ts,np.exp(ln_Dc),frozen)
            fitted_rates=phase(p,Ts,D,fitted)
            ordinary=p.moments(Ts,D,e)
            directed=np.stack((ordinary[3:5],ordinary[3:5]+ordinary[:2]))
            if np.max(abs(directed/fitted_rates-1.))>2e-9:
                raise ArithmeticError('Independent standard FD directed moment control')
            _,_,PF,SF=fd_state(v)
            chart_n,chart_k,*_=fd_state((eta_c,ln_Dc))
            if abs(chart_n/n-1.)>2e-11:
                raise ArithmeticError('Common-bath chart preserves the same fermion count')
            adiabatic=p.moments(Ts,np.exp(ln_Dc),eta_c)
            original=np.stack((adiabatic[3:5],adiabatic[3:5]+adiabatic[:2]))
            if np.min(original)<=0.:
                raise ArithmeticError('Common-bath retained gross rate is positive')
            entropy_gap=SF/(S0*B**3)-1.
            if entropy_gap < -2e-11:
                raise ArithmeticError('Moment-matched FD must maximize fermion entropy')
            c.append(dict(x=x0+t,T_visible=Ts,fitted_eta=float(e),fitted_T=float(D),
                          common_bath_chart_T=float(np.exp(ln_Dc)),common_bath_chart_eta=float(eta_c),
                          common_bath_kinetic_energy_over_frozen=float(chart_k/k),moment_match_error=float(max(abs(form(v)))),
                          frozen_count=float(n),frozen_kinetic_energy=float(k),
                          pressure_fd_over_frozen=float(PF/P),fractional_entropy_gain_fd=entropy_gap,
                          frozen_directed_number_and_energy=raw.tolist(),fd_directed_number_and_energy=fitted_rates.tolist(),
                          frozen_over_fitted=(raw/fitted_rates).tolist(),
                          common_bath_directed_rates=original.tolist(),frozen_over_common_bath=(raw/original).tolist()))
        rows.append(c)
    err=max(np.max(abs(np.array(l[key])-r[key]))
            for l,r in zip(*rows,strict=True)
            for key in ('frozen_over_fitted','frozen_over_common_bath'))
    if err>2e-6:
        raise ArithmeticError(('Frozen shape comparison unresolved',err))
    return dict(scope='Collisionless fermion shape control at fixed visible chart, no dark collision or thermalization inference.',
                prior_sha256=PIN,eos_sha256=EOS,order_error=float(err),
                fields=['pair number per event','event energy'],directions=['positive to dark','inverse loss'],
                rows=rows[-1])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
