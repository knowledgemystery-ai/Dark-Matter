"""Exact linear fixed-FD-daughter control in the continuum event coordinates."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import expit, roots_legendre

from one_to_two_q_first_frozen_seed import M, E_HI, Q_MAX, Q_MIN, coefficient, peak, spontaneous

XI=.99
CUTS=(Q_MIN,.00025,.0005,.0007,.001,.0013,.002,.003,.01,.1,1.,8.,Q_MAX)
AGES=np.array([.0,.005,.01,.01325,.016375,.02])
W=(4*M/(2*math.pi**2))


def frozen_rates(q,inner):
    e0=q+M*M/(4*q)
    node,w=inner
    e=(e0[:,None]+E_HI+(E_HI-e0[:,None])*node)*.5
    integ=(E_HI-e0)*.5
    a=expit(-e)
    c=expit((q[:,None]-e)/XI)
    # Evaluate the directly signed coefficient using positive/negative FD occupancy rather than assumed peak fit.
    source=np.sum(w*a*expit((e-q[:,None])/XI),axis=1)*integ*4*M/q**2
    direct=np.sum(w*(a-c),axis=1)*integ*4*M/q**2
    analytic=np.asarray([coefficient(x,XI) for x in q])
    if np.max(np.abs(direct-analytic)/np.maximum(1,np.abs(analytic)))>5e-10:
        raise ArithmeticError('Independent direct FD difference does not match analytic coefficient')
    return source,analytic


def distribution(q,inner):
    q=np.atleast_1d(q)
    source,growth=frozen_rates(q,inner)
    z=growth[:,None]*AGES
    quot=np.ones_like(z)
    np.divide(np.expm1(z),z,out=quot,where=z!=0)
    f=source[:,None]*AGES*quot
    w=q[:,None]**2/(2*math.pi**2)
    return np.vstack(((f*w).T,(q[:,None]*f*w).T,source[None,:]*w.T))


def integrals(rule,order):
    x,w=roots_legendre(order)
    pieces=[]
    for a,b in zip(CUTS[:-1],CUTS[1:],strict=True):
        lo,hi=math.log(a),math.log(b)
        if rule=='gauss':
            q=np.exp((lo+hi+(hi-lo)*x)*.5)
            y=distribution(q,(x,w))*q
            res=(hi-lo)*.5*np.sum(w*y,axis=1)
        elif rule=='adaptive':
            def fp(lq):
                q=math.exp(lq)
                return distribution(np.array([q]),(x,w))[:,0]*q
            res,err=quad_vec(fp,lo,hi,epsabs=2e-13,epsrel=2e-10,limit=150)
            if err>max(3e-13,2e-8*float(np.max(abs(res)))):
                raise ArithmeticError('Independent adaptive log-q quadrature uncertainty remains large')
        else:
            raise ValueError(rule)
        pieces.append(res)
    return np.asarray(pieces)


def run():
    a=integrals('gauss',48);b=integrals('adaptive',64)
    scales=np.maximum(3e-12,abs(b))
    error=float(np.max(abs(a-b)/scales))
    if error>2e-7 or np.min(a)<0 or np.any(a.sum(axis=0)[[0,len(AGES)]]!=0):
        raise ArithmeticError('Independent integrations, signs or empty initial trajectory failed')
    j=CUTS.index(.001);ag=len(AGES)
    s=float(a[:j,-1].sum());target=spontaneous(XI,.001)
    if abs(s/target-1)>2e-10:
        raise ArithmeticError('Frozen source control does not match independent original cold source')
    rows=[]
    for k,t in enumerate(AGES[1:],start=1):
        n=float(a[:,k].sum());e=float(a[:,ag+k].sum())
        rows.append(dict(tGamma=float(t),generated_T3=n,scalar_mean_q=e/n,
                         cold_q001_share=float(a[:j,k].sum())/n,
                         cold_q003_share=float(a[:CUTS.index(.003),k].sum())/n,
                         cold_q0p1_share=float(a[:CUTS.index(.1),k].sum())/n))
    pp=peak(XI); source,lam=frozen_rates(np.array([pp['q_peak']]),roots_legendre(64))
    assert source[0]>0
    return dict(scope='Continuum q/E coordinates with daughter held at its initial exact FD profile, not the finite evolving-daughter model. Fermion-number and energy budgets are not closed by design.',
                xi=XI,cuts=list(CUTS),independent_error_max=error,
                cold_initial_source=s,cold_source_reference=target,
                lambda_peak=float(lam[0]),q_peak=pp['q_peak'],clocks=rows)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
