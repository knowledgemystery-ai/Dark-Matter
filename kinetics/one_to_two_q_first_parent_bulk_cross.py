"""Separate crossed mother number and energy in the same archived scalar/donor state."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed, deposit
from one_to_two_q_first_receiving_flow_receipt import rd

P='148cdfe4d4ce86338812da720d138c2bd078a4b0bef7622e3700acb86d677b13'
SH='befa81d63a12d575feae93bd932d85eb7e9acbc6b07d0a6952da1b418de91b22'
D='2026-11-29'


def run(results):
    origin,_=rd(results/f'one-to-two-q-first-live-parent-flow-{D}.json',P)
    shape,_=rd(results/f'one-to-two-q-first-parent-moment-reset-{D}.json',SH)
    k=build(2);a=Closed(k,216);n=2*a.n;seed=a.seed()
    active=deposit(a.ps,np.ones_like(k.parentE))>0.
    en,w=a.en[active],a.volume[active]
    W=np.vstack([w,w*en]);N0,E0=W@seed[n:][active]
    cut=k.qphi<.003
    out=[]
    for case,proven in zip(origin['cases'],shape['cases'],strict=True):
        steps=case['steps']
        p,h=rd(results/f'q-first-live-parent-{D}/live-216-n{steps}.json.gz',case['raw_sha256'])
        y=np.asarray(p['terminal_state'])
        if y.shape!=(576,) or not np.isfinite(y).all() or steps!=proven['steps']:
            raise ArithmeticError('Use the exact closed final coordinates for both moments')
        N,E=W@y[n:][active];rows=[]
        for lab,tgt in [('both_current',[N,E]),('number_initial',[N0,E]),('energy_initial',[N,E0]),('both_initial',[N0,E0])]:
            target=np.asarray(tgt)
            def state(x):return expit(x[0]-x[1]*en)
            def f(x):return W@state(x)/target-1
            def J(x):
                d=state(x)*(1-state(x))
                return (W@np.column_stack([d,-en*d]))/target[:,None]
            roots=[root(f,t,jac=J,tol=1e-11) for t in [(0,1),(.1,1.2),(-.08,.8)]]
            v=roots[0].x
            if not all(u.success for u in roots) or max(abs(f(v)))>3e-14 or v[1]<=0 or max(np.max(abs(u.x-v)) for u in roots)>4e-12:
                raise ArithmeticError('Exact constrained FD moments must be found independently')
            z=y.copy();z[n:][active]=state(v);d,g,blocked=a.event(z)
            if blocked.any():raise ArithmeticError('Positive interior required')
            rows.append(dict(kind=lab,number_energy=target.tolist(),mu_over_T=float(v[0]),temperature=float(1/v[1]),
                             relative_moment_error=float(max(abs(f(v)))),total=float(np.sum(d)),cold=float(np.sum(d[cut]))))
        vv=[u['total'] for u in rows];cc=[u['cold'] for u in rows]
        if max(abs(vv[i]-proven['actual_shape_matchedMoments_initialFD_total'][j]) for i,j in [(0,1),(3,2)])>2e-12:
            raise ArithmeticError('End cases must match independently verified shape-only reset')
        def cross(a):return dict(number_initial_at_fixed_current_energy=a[1]-a[0],energy_initial_at_fixed_current_number=a[2]-a[0],
                             interaction=a[3]+a[0]-a[2]-a[1],full_two_moment_gap=a[3]-a[0])
        out.append(dict(steps=steps,raw_sha256=h,combinations=rows,total_rate_effects=cross(vv),cold_rate_effects=cross(cc)))
    return dict(scope='Same archived scalar/donor, FD parent with exact crossed number and energy. Causal statement restricted to instantaneous numerical intervention.',
                closed_reference=P,exact_shape_reference=SH,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
