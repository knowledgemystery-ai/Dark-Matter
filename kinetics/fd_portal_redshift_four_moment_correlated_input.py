"""Distinguish independent from correlated perturbations of the same four increments."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_four_moment_input_sensitivity import FOUR,PIN,STOP
from timelike_portal_onsager_coverage_reference import mchi


def run(four,prior):
    raw=[p.read_bytes() for p in (four,prior)]
    if [sha256(a).hexdigest() for a in raw]!=[FOUR,PIN]:
        raise ValueError('Use the exact finite four-moment reference')
    a,b=map(json.loads,raw)
    x0,_,_,ld,*_=b['live'][-1]; scale=np.exp(ld-(STOP-x0))
    ref=np.array(a['measured_by_band'])
    physical=ref.sum(axis=0)
    tail_exact=ref[4:,1].sum()
    c0,c1=map(np.asarray,(a['rules'][-1]['before'],a['rules'][-1]['after']))
    X=np.array([[1.,0.,0.,0.],[0.,1/scale,0.,0.],[0.,2/(3*scale),-1/scale,0.],[0.,0.,0.,1.]])@np.diag(physical)
    if min(physical)<=0. or tail_exact<=0.:
        raise ArithmeticError('Relative errors need nonzero physical increments')
    rows=[]
    for order in (152,224):
        a,w=quad(order); u=(1+a)*np.sqrt(120.)/2;q=u*u
        p=scale*q; E=np.hypot(p,mchi);K=p*p/(E+mchi);P=p*p/(3*E);V=p*p/E**2
        Y=np.stack((np.ones_like(p),K/scale,K*K/(3*E*scale),V),axis=1)
        Q=np.stack((np.ones_like(p),K,P,V),axis=1)
        T=K*windows(q)[:,4:].sum(axis=1);W=np.exp(3*STOP)*2*scale**3/np.pi**2*w*np.sqrt(120.)*u**5/evaluate(.9,0.,nodes=168)['n']
        f=lambda c:expit(-Y@c)
        z=f(c1); z0=f(c0)
        G=(Y.T*(W*z*(1-z)))@Y
        slope=((W*z*(1-z)*T)@Y@np.linalg.solve(G,X))/tail_exact
        v,R=np.linalg.eigh(G);B=(R/np.sqrt(v))@R.T
        V0=Y@B; frozen=V0.T@(W*z)
        def solve(shift):
            dest=frozen + (X@shift)@B
            def h(t):
                return V0.T@(W*expit(-Y@c1-V0@t))-dest
            def j(t):
                g=expit(-Y@c1-V0@t)
                return -(V0.T*(W*g*(1-g)))@V0
            r=root(h,np.zeros(4),jac=j,tol=2e-12).x
            u=c1+B@r; f1=f(u)
            if max(abs(Q.T@(W*(f1-z0))-physical*(1+shift)))>2e-11 or u[1]+u[2]/3<=0.:
                raise ArithmeticError('Perturbed fit must preserve its physical moment targets')
            return float(W@((f1-z0)*T)/tail_exact)
        diff=np.array([(solve(.001*v)-solve(-.001*v))/.002 for v in np.eye(4)])
        if max(abs(diff-slope))>2e-5*max(max(abs(slope)),1.):
            raise ArithmeticError('All analytical slopes must agree with finite refits')
        checks={}
        for name,dir in (('common_scale',np.ones(4)),('max_linear_box',np.sign(slope))):
            checks[name]=dict(relative_error_direction=dir.tolist(),linear_slope=float(slope@dir),
                              negative_one_percent=solve(-.01*dir),positive_one_percent=solve(.01*dir))
        rows.append(dict(order=order,nominal=solve(np.zeros(4)),slopes=slope.tolist(),finite_difference=diff.tolist(),checks=checks))
    if max(abs(np.array(rows[0]['slopes'])-rows[1]['slopes']))>2e-7:
        raise ArithmeticError('Independent momentum rules for all physical slopes')
    return dict(scope='Structured perturbations in a fixed four-moment reconstruction; not measured covariances or a physical forecast.',
                input_sha256=[FOUR,PIN],fields=['number','kinetic energy','pressure','speed-squared numerator'],rules=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('four',type=Path);p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
