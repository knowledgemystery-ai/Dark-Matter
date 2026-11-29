"""Test a generalized three-moment positive Fermi closure on the same perturbation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_speed_response import INPUTS
from timelike_portal_onsager_coverage_reference import mchi


def run(pair,elastic,refit,prior):
    raw=[p.read_bytes() for p in (pair,elastic,refit,prior)]
    if tuple(sha256(b).hexdigest() for b in raw)!=INPUTS:
        raise ValueError('Exact speed projections and moment-only refit required')
    a,b,c,d=map(json.loads,raw)
    x0,_,_,ld0,*_=d['live'][-1]
    x=c['clock'][-1]
    if x0!=a['start_x'] or x!=a['end_x'] or x!=b['end_x']:
        raise ArithmeticError('Identical terminal chart required')
    r=a['unchanged_background']
    g=np.asarray(a['rates_per_original_dark_count'])
    el=np.asarray(b['spectrum_net_per_original_count'])
    delta=(g[0]-g[1]+el)[:,(0,1,3)]
    scale=np.exp(ld0-(x-x0))
    base=np.asarray(r)
    expect=np.array([base.sum(axis=0),(base+delta).sum(axis=0)])
    n0=evaluate(.9,0.,nodes=168)['n']
    moment_scale=np.array([1.,scale,1.])
    out=[]
    for order in (152,224):
        z,w=quad(order)
        q0=(1+z)*np.sqrt(120.)/2
        q=q0*q0
        P=scale*q
        E=np.hypot(P,mchi)
        K=P*P/(E+mchi)
        speed=P*P/E**2
        W=np.exp(3*x)*2*scale**3/np.pi**2*w*np.sqrt(120.)*q0**5/n0
        basis=np.stack((np.ones_like(q),K/scale,speed),axis=1)
        weights=windows(q)
        def probs(v):
            a=basis@v
            f=expit(-a)
            return f,f*expit(a)
        def jac(v):
            _,d=probs(v)
            return -(basis.T*(W*d))@basis
        res=[]
        for key,moment in zip(('before','after'),expect,strict=True):
            target=moment/moment_scale
            seed=c['rules'][-1]
            T=seed['T_'+key]; eta=seed['eta_'+key]
            u=np.array([mchi/T-eta,scale/T,0.])
            obj=lambda u:basis.T@(W*probs(u)[0])/target-1.
            v=root(obj,u,jac=lambda u:jac(u)/target[:,None],tol=2e-12).x
            if v[1]<=0. or max(abs(obj(v)))>2e-12:
                raise ArithmeticError('Positive normalizable three-moment fit not resolved')
            res.append((v,float(max(abs(obj(v)))),float(np.linalg.cond(jac(v)))))
        q0,q1=res[0][0],res[1][0]
        df=probs(q1)[0]-probs(q0)[0]
        pred=((basis.T*(W*df))@weights).T*moment_scale
        residual=delta-pred
        if np.max(abs(residual.sum(axis=0)))>2e-11:
            raise ArithmeticError('All three moments must agree after the projection')
        out.append(dict(order=order,parameters_before=q0.tolist(),parameters_after=q1.tolist(),
                        residual=[r[1] for r in res],condition_of_dimensionless_basis=[r[2] for r in res],
                        predicted=pred.tolist(),direct_minus_predicted=residual.tolist()))
    fg=np.asarray(out[0]['predicted'])
    ff=np.asarray(out[-1]['predicted'])
    err=float(np.max(abs(fg-ff)))
    if err>2e-9:
        raise ArithmeticError('Independent three-moment shape rules disagree')
    one=float(delta[4:,1].sum())
    two=c['fd_fit_tail_q8_kinetic_change']
    three=float(ff[4:,1].sum())
    return dict(scope='Maximum-entropy three-moment ansatz for this first-order source; no physical thermalization claim.',
                input_sha256=list(INPUTS),physical_moments=['number','endpoint kinetic energy','endpoint count-weighted squared speed'],
                basis='f=1/(1+exp(c0+c1*K/Tref+c2*v^2)), c1>0',reference_T=scale,
                exact_first_order_delta=delta.tolist(),rules=out,cross_rule_discrepancy=err,
                smooth_q8_kinetic_change=[one,two,three],two_and_three_over_exact=[two/one,three/one])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('pair','elastic','refit','prior'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
