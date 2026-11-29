"""Test the effect of a synthetic covariance choice in the softened fit."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import root
from scipy.special import expit
from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_four_moment_input_sensitivity import FOUR,PIN,STOP
from timelike_portal_onsager_coverage_reference import mchi

STRESS=((0.,0.),(-.01,-.01),(.01,.01),(-.01,.01),(.01,-.01))


def run(four,prior):
    raw=[p.read_bytes() for p in (four,prior)]
    if [sha256(x).hexdigest() for x in raw]!=[FOUR,PIN]:
        raise ValueError('Exact four-moment chart required')
    r,s=map(json.loads,raw)
    x0,_,_,ld,*_=s['live'][-1]; scale=np.exp(ld-(STOP-x0))
    box=np.asarray(r['measured_by_band'])
    target=box[4:,1].sum()
    D=box.sum(axis=0)/np.array([1.,scale,scale,1.])
    if min(D)<=0. or target<=0.:
        raise ArithmeticError('Relative stress uses positive projected increments')
    c0=np.asarray(r['rules'][-1]['before'])
    c0=np.array([c0[0],c0[1]+2*c0[2]/3,-c0[2],c0[3]])
    rules=[]
    for n in (152,224):
        a,w=quad(n);z=(1+a)*np.sqrt(120.)/2;q=z*z
        p=scale*q;E=np.hypot(p,mchi);K=p*p/(E+mchi);P=p*p/(3*E);V=p*p/E**2
        Y=np.stack((np.ones_like(p),K/scale,P/scale,V),axis=1)
        W=np.exp(3*STOP)*2*scale**3/np.pi**2*w*np.sqrt(120.)*z**5/evaluate(.9,0.,nodes=168)['n']
        tail=K*windows(q)[:,4:].sum(axis=1)
        f0=expit(-Y@c0); fixed=Y.T@(W*f0)
        G=(Y.T*(W*f0*(1-f0)))@Y
        H=(G[2:,2:]-G[2:,:2]@np.linalg.solve(G[:2,:2],G[:2,2:]))/np.outer(D[2:],D[2:])
        rows=[]
        for rho in (-.9,0.,.9):
            corr=np.array([[1.,rho],[rho,1.]])
            l=eigh(H,corr,eigvals_only=True)
            if min(l)<=0.:
                raise ArithmeticError('Positive conditional covariance needed')
            Q=np.zeros((4,4)); Q[2:,2:]=l[0]*corr*np.outer(D[2:],D[2:])
            v,U=np.linalg.eigh(G+Q);B=(U/np.sqrt(v))@U.T
            A=Y@B; records=[]
            for a,b in STRESS:
                meas=D*(1+np.array([0.,0.,a,b]))
                goal=(fixed+meas)@B
                def residual(u):
                    z=expit(-Y@c0-A@u)
                    return A.T@(W*z)-((B@u)@Q)@B-goal
                def jac(u):
                    z=expit(-Y@c0-A@u)
                    return -(A.T*(W*z*(1-z)))@A-B.T@Q@B
                u=root(residual,np.zeros(4),jac=jac,tol=2e-12).x
                c=c0+B@u
                diff=expit(-Y@c)-f0
                y=Y.T@(W*diff)
                if max(abs(residual(u)))>2e-11 or max(abs(y[:2]-D[:2]))>2e-11 or c[1]+c[2]/3<=0.:
                    raise ArithmeticError('Exact hard moments and positive ultraviolet logit required')
                records.append(dict(relative_errors=[a,b],tail_over_direct=float(W@(tail*diff)/target)))
            val=[h['tail_over_direct'] for h in records]
            rows.append(dict(prescribed_correlation=rho,weak_generalized_gram=float(l[0]),nominal=val[0],
                             common_corners=sorted(val[1:3]),opposed_corners=sorted(val[3:5]),samples=records))
        rules.append(dict(order=n,rows=rows))
    err=max(abs(a['tail_over_direct']-b['tail_over_direct'])
            for u,v in zip(rules[0]['rows'],rules[1]['rows'],strict=True)
            for a,b in zip(u['samples'],v['samples'],strict=True))
    if err>2e-8:
        raise ArithmeticError('Independent rules resolve the tested responses')
    return dict(scope='Synthetic correlation and finite stress directions, no measured covariance or statistical optimality.',
                exact_inputs=[FOUR,PIN],strength_rule='Smallest generalized conditional Gram eigenvalue for each covariance.',
                rule_tail_ratio_maximum_difference=float(err),rules=rules)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('four',type=Path);p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
