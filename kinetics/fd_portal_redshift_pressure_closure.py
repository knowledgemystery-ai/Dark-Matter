"""Compare pressure and speed constrained closures for the same finite perturbation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate, quad
from fd_portal_redshift_first_order_pair_source import PIN, windows
from timelike_portal_onsager_coverage_reference import mchi

INPUTS=('130ea0c14bc47b1adec78fd5245c5e187e28633c54ab6f091dc6acd9760db824','9a2ed5bec6fbe2b4b77e8a2b747a41cb702c1c611671318d4339f5985c83fff7','f95f8ff30348e8e14d2df1eea3814a4da784a35f908276df4aca6cfbb962d5d8',PIN)


def run(pair, elastic, speed, prior):
    raw=[p.read_bytes() for p in (pair,elastic,speed,prior)]
    if tuple(sha256(v).hexdigest() for v in raw)!=INPUTS:
        raise ValueError('Need exact signed source and speed reference receipts')
    a,b,c,d=map(json.loads,raw)
    x0,_,_,ld,*_=d['live'][-1]
    x=a['end_x']; scale=np.exp(ld-(x-x0))
    if (x0,x)!=(b['start_x'],b['end_x']) or a['start_x']!=x0:
        raise ArithmeticError('Clock mismatch')
    base=np.asarray(a['unchanged_background'])
    D=np.asarray(a['rates_per_original_dark_count'])
    delta=(D[0]-D[1]+np.asarray(b['spectrum_net_per_original_count']))[:,(0,1,3)]
    d0=delta.sum(axis=0)
    truth_speed=np.array(c['exact_first_order_delta'])[:,2].sum()
    if abs(d0[0]-np.array(c['exact_first_order_delta'])[:,0].sum())>2e-12:
        raise ArithmeticError('Same prescribed number increment')
    results=[]
    for order in (152,224):
        g,w=quad(order); t=(1+g)*np.sqrt(120.)/2; q=t*t
        p=scale*q; E=np.hypot(p,mchi); K=p*p/(E+mchi); P=p*p/(3*E); V=p*p/E**2
        W=np.exp(3*x)*2*scale**3/np.pi**2*w*np.sqrt(120.)*t**5/evaluate(.9,0.,nodes=168)['n']
        # At small velocity P nearly equals 2K/3. Fit the actual independent
        # positive remainder rather than subtracting nearly parallel columns.
        A=np.stack((np.ones_like(p),K/scale,K*K/(3*E*scale)),axis=1)
        Z=np.stack((np.ones_like(p),K/scale,V),axis=1)
        def fit(data):
            y=data.sum(axis=0)
            target=np.array([y[0],y[1]/scale,(2*y[1]/3-y[2])/scale])
            f=lambda u:expit(-A@u)
            def fun(u):
                return A.T@(W*f(u))/target-1.
            def jac(u):
                F=f(u)
                return (-(A.T*(W*F*(1-F)))@A)/target[:,None]
            q=root(fun,[.9,.97,2.],jac=jac,tol=2e-12).x
            if np.max(abs(fun(q)))>2e-12 or q[1]+q[2]/3<=0.:
                raise ArithmeticError('Pressure-constrained fit must be resolved and normalizable')
            return f(q),q
        f,u=fit(base); g,v=fit(base+delta)
        df=g-f
        s=c['rules'][-1]
        ds=expit(-Z@np.array(s['parameters_after']))-expit(-Z@np.array(s['parameters_before']))
        diag=np.array([W@df,W@(df*K),W@(df*P)])
        if max(abs(diag-d0))>2e-11:
            raise ArithmeticError('Check all three physical projected increments')
        tail=windows(q)[:,4:].sum(axis=1)
        results.append(dict(order=order,pressure_fit_before=u.tolist(),pressure_fit_after=v.tolist(),
                            physical_increments=diag.tolist(),pressure_fit_tail_kinetic=float(W@(df*K*tail)),
                            pressure_fit_speed_numerator=float(W@(df*V)),speed_fit_pressure=float(W@(ds*P))))
    keys=('pressure_fit_tail_kinetic','pressure_fit_speed_numerator','speed_fit_pressure')
    err=max(abs(results[0][k]-results[1][k]) for k in keys)
    if err>2e-11:
        raise ArithmeticError('Independent momentum meshes disagree on held observables')
    return dict(scope='Positive moment closure on a prescribed first-order perturbation, not transport.',
                inputs=list(INPUTS),physical_exact_increments=d0.tolist(),exact_speed_numerator=float(truth_speed),
                exact_tail_kinetic=c['smooth_q8_kinetic_change'][0],
                speed_fit_tail_kinetic=c['smooth_q8_kinetic_change'][2],
                rules=results,maximum_rule_difference=err)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('pair','elastic','speed','prior'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
