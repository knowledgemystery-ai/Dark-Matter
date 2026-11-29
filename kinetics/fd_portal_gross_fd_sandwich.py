"""Cheap two-sided vacuum FD rate envelopes from mass and occupation bounds."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit, gamma, gammaincc, kve, roots_legendre

from boost_axis_elastic_heat_reference import leptons
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_positive_tail_budget import mb_pair
from fd_portal_qcd_window_switch_off import EOS
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import V, factor, mchi, width

PIN = '0daa7f9522725b4c4d23cfd4ef386b51d71d35a85bf1f6ffb164b054e9343f8a'


def mb_rows(T, n):
    lo,hi=2*mchi,max(2*V,100*T,2*max(leptons))
    q,w=roots_legendre(n)
    left=sorted({e for e in (lo,hi,V,*(2*m for m in leptons),
                   *(V+i*width for i in (-1000,-300,-100,-30,-10,0,10,30,100,300,1000)),
                   *(T*j for j in (1,2,4,7,10,15,22,35,50,70,90,100))) if lo<=e<=hi})
    a,b=np.array(left[:-1]),np.array(left[1:])
    z=(1.+q)/2
    u=np.log(b/a)[:,None]
    E=a[:,None]*np.exp(u*z*z)
    jac=E*u*z*w
    s=E*E
    x=E/T
    thermal=T*np.exp(-x)
    k1,k0=kve(1,x),kve(0,x)
    # Per event for annihilation count, multiply by two only at the end.
    moment=np.array([2*thermal*k1, thermal*(2*T*k1+E*k0)])
    base=factor*(s+2*mchi*mchi)*E**3*np.sqrt(np.maximum(1-lo*lo/s,0.))
    base*=2*E*jac/((s-V*V)**2+(V*width)**2)
    vals=np.asarray([np.sum(moment*base*(1+2*m*m/s)*np.sqrt(np.maximum(1-4*m*m/s,0.)),axis=(1,2))
                     for m in leptons])
    pref=8*factor*T*np.sqrt(np.pi*T/2)*(1+3*T/(8*hi))
    tail=lambda y: T**y*gamma(y)*gammaincc(y,hi/T)
    v=np.array([2*pref*tail(2.5),pref*(tail(3.5)+2*T*tail(2.5))])
    return vals,vals+v


def envelope(T,D,eta,n):
    p,ph=mb_rows(T,n)
    q,qh=mb_rows(D,n)
    weight=expit(np.asarray(leptons)/T)**2*expit(mchi/D-eta)**2
    eb=np.exp(2*eta)
    lower=np.stack((weight@p,eb*(weight@q)))
    upper=np.stack((ph.sum(axis=0),eb*qh.sum(axis=0)))
    return lower,upper


def box_sign(T, D, eta, t_radius=.002, eta_radius=.01):
    """Uniform inequalities for a rectangle in log T, log D and eta."""
    t_min,t_max=T*np.exp(np.array([-t_radius,t_radius]))
    d_max=D*np.exp(t_radius)
    e_max=eta+eta_radius
    # MB spectra for fixed positive event moment are monotone in bath
    # temperature. Occupation floors move in the opposite direction.
    v,u=mb_rows(t_min,40)
    _,q=mb_rows(d_max,40)
    floor=expit(np.asarray(leptons)/t_max)**2*expit(mchi/d_max-e_max)**2
    margin=floor@v-np.exp(2*e_max)*q.sum(axis=0)
    if min(margin)<=0. or not d_max<t_min:
        raise ArithmeticError(('Uniform forward/heat sign not certified over this box',T,D,eta,margin))
    return dict(log_temperature_half_width=t_radius,eta_half_width=eta_radius,
                minimum_visible_T=float(t_min),maximum_dark_T=float(d_max),
                margin_over_monotone_forward_upper=(margin/u.sum(axis=0)).tolist())


def run(eos, prior):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(prior.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Need the exact accepted low-temperature states and EOS')
    a=json.loads(prior.read_bytes())
    x0,*use=a['live'][-1]
    state=np.asarray(use[:3])
    sm=StandardModel(eos)
    fine=CombinedExpansion(sm,PositivePortal((17,44,32)),168)
    stop=np.log(sm.state(state[0])[2]/sm.state(.0107)[2])/3.

    def measure(xx,T,e,ld):
        D=np.exp(ld)
        ml,mu=envelope(T,D,e,40)
        al,au=envelope(T,D,e,24)
        error=max(np.max(abs(al/ml-1)),np.max(abs(au/mu-1)))
        if error>3e-8 or abs(mb_pair(T,40).sum()/mu[0,0]-1)>2e-10:
            raise ArithmeticError('Independent MB normalizations or integration order')
        E=fine.p.moments(T,D,e)
        exact=np.array([[2*E[3],E[4]],[2*(E[0]+E[3]),E[1]+E[4]]])
        if np.any(exact<ml*(1-2e-8)) or np.any(exact>mu*(1+2e-8)):
            raise ArithmeticError(('Positive-spin FD probability bounds',T,D,e,exact,ml,mu))
        margin=ml[0]-mu[1]
        theta=2*e+2*mchi*(1/T-1/D)
        return dict(x=float(xx), visible_T=T,dark_T=float(D),eta=e,threshold_affinity=float(theta),
                    exact=exact.tolist(),lower=ml.tolist(),upper=mu.tolist(),
                    lower_net_margin_relative_to_forward_upper=(margin/mu[0]).tolist(),
                    proves_timelike_forward=[bool(v>0) for v in margin],
                    proves_total_heat_into_dark=bool(margin[1]>0. and D<=T),
                    quadrature_error=float(error), uniform_parameter_box=box_sign(T,D,e))

    live=[measure(*row[:4]) for row in a['live']]
    off=[measure(x0+u,*fine.drift_chart(state,u)) for u in np.linspace(0.,stop,33)]
    return dict(scope='Pointwise analytic enclosure at specified states, not a time-continuous certificate.',
                prior_sha256=PIN,eos_sha256=EOS,units=['physical dark number rate','timelike energy rate'],
                orientation=['visible to dark','dark to visible'],accepted_live=live,collision_off_chart=off)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
