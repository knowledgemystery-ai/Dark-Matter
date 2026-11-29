"""Remove only nonthermal mother shape while exactly retaining its two moments."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed, deposit
from one_to_two_q_first_receiving_flow_receipt import rd

D='2026-11-29'
LIVE='148cdfe4d4ce86338812da720d138c2bd078a4b0bef7622e3700acb86d677b13'


def fit(a,p,active):
    """Exact entropy maximum on active nodes; leave disconnected cells unchanged."""
    e,w=a.en[active],a.volume[active]
    moments=np.vstack([w,w*e])
    target=moments@p[active]
    def eval(x):
        q,b=x
        return expit(q-b*e)
    def fun(x):
        return moments@eval(x)/target-1
    def jac(x):
        f=eval(x);j=f*(1-f)
        return (moments@np.vstack([j,-e*j]).T)/target[:,None]
    xs=[]
    for seed in ((0.,1.),(.2,.6),(-.5,1.4)):
        u=root(fun,seed,jac=jac,tol=1e-11)
        if not u.success or max(abs(fun(u.x)))>3e-14 or u.x[1]<=0:
            raise ArithmeticError('Positive temperature constrained parent fit must close both moments')
        xs.append(u.x)
    if np.max(abs(np.asarray(xs)-xs[0]))>5e-12:
        raise ArithmeticError('Multiple seeds must recover the same entropy maximum')
    out=p.copy();out[active]=eval(xs[0])
    return out,xs[0],float(max(abs(fun(xs[0]))))


def run(results):
    history,_=rd(results/f'one-to-two-q-first-live-parent-flow-{D}.json',LIVE)
    k=build(2);a=Closed(k,216);n=a.n
    active=deposit(a.ps,np.ones_like(k.parentE))>0
    y0=a.seed()
    rows=[]
    for trace in history['cases']:
        s=trace['steps']
        z,d=rd(results/f'q-first-live-parent-{D}/live-216-n{s}.json.gz',trace['raw_sha256'])
        y=np.asarray(z['terminal_state']);p=y[2*n:]
        if (y.shape!=(576,) or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all()
            or not np.array_equal(p[~active],y0[2*n:][~active])):
            raise ArithmeticError('Original held-geometry active configuration')
        v,x,closure=fit(a,p,active)
        m,e,dv=[a.event(np.r_[y[:2*n],f])[0] for f in (p,v,y0[2*n:])]
        q=k.qphi<.003
        J=[float(x.sum()) for x in (m,e,dv)]
        JC=[float(x[q].sum()) for x in (m,e,dv)]
        if not np.isfinite(J).all() or min(J)<=0 or min(JC)<=0:
            raise ArithmeticError('Use exact archived positive whole and cold rates')
        rows.append(dict(steps=s,raw_sha256=d,active_parent_cells=int(active.sum()),
            fit_mu_over_T=float(x[0]),fit_temperature_over_original=float(1/x[1]),
            active_number_energy_relative_error=closure,actual_shape_matchedMoments_initialFD_total=J,
            actual_shape_matchedMoments_initialFD_cold=JC,
            total_parent_swap_gap_recovered_by_shape_only=(J[1]-J[0])/(J[2]-J[0]),
            cold_parent_swap_gap_recovered_by_shape_only=(JC[1]-JC[0])/(JC[2]-JC[0])))
    return dict(scope='Instantaneous archived state. Shape-only FD reset retains active parent N and E. Not elastic scattering or a subsequent trajectory.',
                exact_closed_receipt=LIVE,cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
