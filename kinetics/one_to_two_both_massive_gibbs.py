"""Positive stationary massive-daughter reference and exact finite-clock free-energy gap."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit,xlogy

from one_to_two_both_massive_conservative import BothMassive
from one_to_two_massive_donor_event_stage import M,XI,G
from one_to_two_q_first_gibbs_reference import exact_active

DATE='2026-11-29'
FLOW='086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b'


def continuum(k):
    chi=k.m;phi=k.toy.mu
    V=1/(2*np.pi**2)
    def integ(f):
        return V*quad(lambda p:p*p*f(p),0,80,epsabs=2e-12,epsrel=2e-10)[0]
    def bose(p,mu):
        e=np.hypot(p,phi)
        return 1/np.expm1(e-mu)
    seed=G*integ(lambda p:expit(-np.hypot(p,chi)/XI))
    def balance(mu):
        return integ(lambda p:bose(p,mu))-G*integ(lambda p:expit(-mu-np.hypot(p,chi)))+seed
    mu=brentq(balance,-2,0,xtol=2e-14)
    return dict(mu_scalar=mu,scalar_N=integ(lambda p:bose(p,mu)),number_residual=balance(mu))


def solve(k,y):
    p,c=exact_active(k);n=k.nq
    v=k.phi_volume[p];w=k.chi_volume[c]
    eps=k.phi_energy[p];d=k.chi_energy[c]
    seed=k.seed()[n:]
    a,b=y[:n][p],y[n:][c];b0=seed[c]
    if np.any(y[:n][~p]!=0) or not np.array_equal(y[n:][~c],seed[~c]):
        raise ArithmeticError('Inactive shell count must remain its own invariant')
    D0=float(w@b0); D=float(w@b-v@a)
    if abs(D-D0)>3e-12:raise ArithmeticError('Retain exact active paired count difference')
    def eq(mu):
        return 1/np.expm1(eps-mu),expit(-mu-d)
    def balance(mu):
        x,z=eq(mu)
        return float(w@z-v@x-D0)
    mu=brentq(balance,-2,0,xtol=1e-14)
    x,z=eq(mu)
    s=y.copy();s[:n][p]=x;s[n:][c]=z
    r,g,block=k.event(s);diff=float(max(abs(r)/g))
    if diff>2e-12 or block.any() or abs(balance(mu))>3e-13:
        raise ArithmeticError('Require detailed balance and retained active count')
    def logs(a):
        inv=np.zeros_like(a);np.divide(1.,a,out=inv,where=a>1e-300)
        return np.log1p(inv)
    def F(x,z):
        return float(v@(eps*x-np.log1p(x)-x*logs(x))+
                     w@(d*z+xlogy(z,z)+xlogy(1-z,1-z)))
    def KL(a,b):
        B=a*(logs(x)-logs(a))+np.log1p(x)-np.log1p(a)
        C=xlogy(b,b/z)+xlogy(1-b,(1-b)/(1-z))
        return float(v@B+w@C)
    f=F(x,z)
    g0=F(np.zeros_like(x),b0)-f
    g2=F(a,b)-f
    residual=max(abs(g0-KL(np.zeros_like(x),b0)),abs(g2-KL(a,b)))
    if residual>4e-13 or not 0<g2<g0:
        raise ArithmeticError('Independent thermodynamic gap and sign')
    N=float(v@x)
    q=k.avg_q[p];r=k.edges
    share=(np.maximum(np.minimum(.003,r[1:])**3-r[:-1]**3,0)/(r[1:]**3-r[:-1]**3))[p]
    return dict(mu_scalar=mu,mu_donor=-mu,stationary_N=N,archived_N=float(v@a),
         stationary_mean_q_T=float((v*x)@q/N),archived_mean_q_T=float((v*a)@q/(v@a)),
         stationary_q003_cold_absolute=float((v*x)@share),archived_q003_cold_absolute=float((v*a)@share),
         number_invariant_residual=D-D0,maximum_event_balance_relative=diff,
         initial_gap=g0,late_gap=g2,fraction_initial_gap_dissipated=1-g2/g0,
         independent_gap_residual=residual)


def run(results):
    b=(results/f'one-to-two-both-massive-fixed-flow-{DATE}.json').read_bytes()
    if sha256(b).hexdigest()!=FLOW:raise ArithmeticError('Exact retained dual mass clock family')
    out=[]
    for a in json.loads(b)['cases']:
        u=a['scalar_over_M'];k=BothMassive(u);core=a['rows'][-1]
        b=(results/f'both-massive-fixed-flow-{DATE}/u{u}-n16000.json').read_bytes()
        if sha256(b).hexdigest()!=core['raw_sha256']:raise ArithmeticError('Exact finite terminal witness')
        r=json.loads(b);x=np.asarray(r['terminal_state'])
        out.append(dict(scalar_over_M=u,archived_sha256=core['raw_sha256'],
                        discrete=solve(k,x),untruncated_continuum_comparison=continuum(k)))
    return dict(scope='Active Gibbs reference at fixed parent and conserved pair count, no reached equilibrium or dark-matter claim.',exact_flow_sha256=FLOW,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
