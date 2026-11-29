"""Tradeoffs for a controlled family of candidate third-moment constraints."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate, quad
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_pressure_closure import INPUTS
from timelike_portal_onsager_coverage_reference import mchi

SPEED=('cb755d504ed453b5693068e30572ae3015c9736c336a0d33636d9fe74fe92058','c4b07b87abe29d0bdde587d27b7286c31d9afacf1efa6a72777c6ff049f813cd')


def run(pair,elastic,speed_pair,speed_elastic,prior):
    data=[p.read_bytes() for p in (pair,elastic,speed_pair,speed_elastic,prior)]
    if tuple(sha256(s).hexdigest() for s in data)!=INPUTS[:2]+SPEED+(INPUTS[-1],):
        raise ValueError('Need exact pressure and speed projection receipts')
    pp,ep,pv,ev,p0=map(json.loads,data)
    x0,_,_,ld,*_=p0['live'][-1]
    x=pp['end_x']; scale=np.exp(ld-(x-x0))
    for d in (ep,pv,ev):
        if (d['start_x'],d['end_x'])!=(x0,x):
            raise ArithmeticError('Comparing different perturbation clocks')
    def net(a,b):
        r=np.asarray(a['rates_per_original_dark_count'])
        return (r[0]-r[1]+np.asarray(b['spectrum_net_per_original_count']))[:,(0,1,3)]
    A,B=net(pp,ep),net(pv,ev)
    if np.max(abs(A[:,:2]-B[:,:2]))>2e-12:
        raise ArithmeticError('Projections must describe the same perturbation')
    base=np.column_stack((pp['unchanged_background'],np.asarray(pv['unchanged_background'])[:,2]))
    change=np.column_stack((A,B[:,2]))
    z0=base.sum(axis=0); z1=(base+change).sum(axis=0)
    R0=2*z0[1]/3-z0[2]; V0=z0[3]
    target_tail=change[4:,1].sum()
    if min(R0,V0,target_tail)<=0.:
        raise ArithmeticError('Positive measured normalizers')
    fitset=[]
    for order in (152,224):
        a,w=quad(order);t=(a+1)*np.sqrt(120.)/2
        q=t*t; p=scale*q; E=np.hypot(p,mchi); K=p*p/(E+mchi)
        P=p*p/(3*E); V=p*p/E**2
        M=np.exp(3*x)*2*scale**3/np.pi**2*w*np.sqrt(120.)*t**5/evaluate(.9,0.,nodes=168)['n']
        tail=windows(q)[:,4:].sum(axis=1)
        scans=[]
        for lam in (0.,.25,.5,.75,1.):
            Y=np.stack((np.ones_like(p),K/scale,(1-lam)*V/V0 + lam*K*K/(3*E*R0)),axis=1)
            seed=np.array([.9,.97,0.])
            fit=[]
            for end in (z0,z1):
                goal=np.array([end[0],end[1]/scale,(1-lam)*end[3]/V0+lam*(2*end[1]/3-end[2])/R0])
                def f(u):return expit(-Y@u)
                def obj(u):return Y.T@(M*f(u))/goal-1
                def j(u):
                    v=f(u)
                    return (-(Y.T*(M*v*(1-v)))@Y)/goal[:,None]
                seed=root(obj,seed,jac=j,tol=2e-12).x
                if max(abs(obj(seed)))>2e-12 or seed[1]/scale+seed[2]*lam/(3*R0)<=0.:
                    raise ArithmeticError('Need resolved and normalizable positive fit')
                fit.append(f(seed))
            d=fit[1]-fit[0]
            mix=float(M@(d*Y[:,2]))
            target_mix=(1-lam)*(z1[3]-z0[3])/V0+lam*(2*(z1[1]-z0[1])/3-(z1[2]-z0[2]))/R0
            if max(abs(M@d-(z1[0]-z0[0])),abs(M@(d*K)-(z1[1]-z0[1])),abs(mix-target_mix))>2e-11:
                raise ArithmeticError('Constraint response must match first-order physical targets')
            scans.append(dict(pressure_remainder_weight=lam,held_tail_ratio=float(M@(d*K*tail)/target_tail),
                              pressure_ratio=float(M@(d*P)/(z1[2]-z0[2])),speed_ratio=float(M@(d*V)/(z1[3]-z0[3])),
                              fit_tail_number=float(M@(d*tail))))
        fitset.append(scans)
    keys=('held_tail_ratio','pressure_ratio','speed_ratio','fit_tail_number')
    err=max(abs(a[k]-b[k]) for a,b in zip(*fitset,strict=True) for k in keys)
    if err>2e-8:
        raise ArithmeticError('Held responses not resolved across quadratures')
    return dict(scope='Finite mixture of candidate third moments for this specific prescribed perturbation.',
                exact_inputs=list(INPUTS[:2]+SPEED+(INPUTS[-1],)),cross_rule_difference=err,
                exact_number_pressure_speed_increments=change[:,(0,2,3)].sum(axis=0).tolist(),
                exact_q8_kinetic_increment=float(target_tail),rows=fitset[-1])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('pair','elastic','speed_pair','speed_elastic','prior'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
