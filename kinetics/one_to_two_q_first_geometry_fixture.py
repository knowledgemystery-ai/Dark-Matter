"""Positive independent q/E event quadrature, static admission only."""
import argparse
import json
import math

import numpy as np
from scipy.special import expit, roots_legendre

from one_to_two_entropy_event_trial import model
from one_to_two_q_first_frozen_seed import M, E_HI, Q_MAX, Q_MIN, spontaneous


def parts(lo,hi,knots):
    return np.r_[lo,knots[(knots>lo)&(knots<hi)],hi]


def tiles(edges,x,w):
    a,b=edges[:-1,None],edges[1:,None]
    return ((a+b+(b-a)*x)/2).ravel(),((b-a)*w/2).ravel()


def build(order,g=2,receiving_n=None):
    k=model(g)
    if receiving_n is not None:
        if not 90<=receiving_n<=480:
            raise ValueError('Bound this independent static receiving-grid fixture')
        k=type(k)(receiving_n,240,120)
    m=k.M1_T
    if m!=M:
        raise ArithmeticError('Same original physical (not numerical) kinematics required')
    mu,wm=roots_legendre(order)
    qs,ws=tiles(parts(Q_MIN,Q_MAX,np.unique(np.r_[k.avg_q,.001,.003,.01,.1])),mu,wm)
    en=[];q_all=[];weights=[]
    for q,w in zip(qs,ws,strict=True):
        lo=q+m*m/(4*q)
        e,v=tiles(parts(lo,E_HI,k.avg_q+q),mu,wm)
        en.append(e);q_all.append(np.full(len(e),q));weights.append(v*w)
    E=np.concatenate(en); p=np.concatenate(q_all)
    k.qphi=p;k.qchi=E-p;k.parentE=E;k.parent_fermi=expit(-E)
    k.rateprefactor=(4*m/(2*math.pi**2))*np.concatenate(weights)
    k.ip,k.wp=k._interp_weights(k.qphi)
    k.ic,k.wc=k._interp_weights(k.qchi)
    if np.any(k.rateprefactor<=0):
        raise ArithmeticError('Positive independent quadrature required')
    return k


def run(order):
    k=build(order)
    gate=k.gate()
    use=k.qphi<.001
    m0=k.rateprefactor*k.parent_fermi
    values=[float(np.sum(m0[use])),float(np.sum(m0[use]*expit(k.qchi[use]/.99)))]
    target=[spontaneous(0.,.001),spontaneous(.99,.001)]
    errors=[v/r-1 for v,r in zip(values,target,strict=True)]
    return dict(scope='Positive independent q-first static fixture around original G180 receiving shells; no time integration.',
                order_per_q_and_E_piece=order,events=len(k.qphi),q_direct_min=float(min(k.qphi)),q_direct_max=float(max(k.qphi)),
                seeded_and_empty_reference=target,empty_then_seeded_cold_sources=values,
                relative_errors=errors,all_quantum_thermodynamic_static_gates=gate)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('order',type=int,choices=(1,2,3))
    print(json.dumps(run(p.parse_args().order),indent=2,allow_nan=False))
