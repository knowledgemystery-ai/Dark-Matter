"""Instantaneous sensitivity to releasing the mother at the same archived daughters."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import pair_logits
from one_to_two_fixed_bath_late_rate_budget import SOURCE, exact_terminal
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed


def observe(a,y):
    k=a.k;n=k.nq;b,c,p=np.split(y,[n,2*n])
    u,_=pair_logits(b,k.ip,k.wp,True)
    v,_=pair_logits(c,k.ic,k.wc,False)
    A,block=pair_logits(p,a.pi,a.pw,False)
    x,z,g=a.derivative(y)
    if block.any() or max(abs(z-k.event(y[:2*n])[0])/np.maximum(g,1e-100))>3e-14:
        raise ArithmeticError('Preserve the held parent at the base point')
    dp=x[2*n:]
    q=dp/(p*(1-p))
    dA=A*(1-A)*((1-a.pw)*q[a.pi]+a.pw*q[a.pi+1])
    d=k.rateprefactor*(1+u-v)*dA
    mask=k.qphi<.003
    base=float(np.sum(z));cold=float(np.sum(z[mask]))
    deriv=float(d.sum());cold_deriv=float(d[mask].sum())
    errs=[]
    for eps in (1e-6,2.5e-7):
        yp=y.copy();ym=y.copy();yp[2*n:]+=eps*dp;ym[2*n:]-=eps*dp
        if min(yp[2*n:])<0 or min(ym[2*n:])<0 or max(yp[2*n:])>1 or max(ym[2*n:])>1:
            raise ArithmeticError('Centered directional comparison must stay admissible')
        df=(a.event(yp)[0]-a.event(ym)[0])/(2*eps)
        errs.append(max(abs(df.sum()/deriv-1.),abs(df[mask].sum()/cold_deriv-1.)))
    if max(errs)>5e-6:
        raise ArithmeticError('Analytic event-odds tangent disagrees with numerical directional difference')
    return dict(actual_initial_instantaneous_number_slope=base,initial_cold_direct_event_slope=cold,
                rhs_parent_only_number_slope_derivative=deriv,
                rhs_parent_only_cold_slope_derivative=cold_deriv,
                parent_only_local_number_rate_timescale=-base/deriv,
                parent_only_local_cold_rate_timescale=-cold/cold_deriv,
                centered_relative_residuals=errs)


def run(results):
    k=build(2);rows=[]
    for N in (144,216):
        a=Closed(k,N); seed=a.seed()[2*k.nq:]
        for f,t,steps in zip(SOURCE['qE2'],(.01,.02),(8000,16000),strict=True):
            x,h=exact_terminal(results,f,t,steps)
            rows.append(dict(parent_shells=N,clock=t,archived_state_sha256=h,**observe(a,np.r_[x,seed])))
    return dict(scope='Parent-only directional derivative around the original fixed-parent archived scalar/donor state; never an extrapolated evolution.',
                cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
