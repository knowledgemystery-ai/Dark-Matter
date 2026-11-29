"""Repeat the admitted finite receiver ladder at 480 shells with factorized stage."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from one_to_two_entropy_event_capacity_limiter import Stage
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_frozen_seed import spontaneous

SHELLS=480
AGE=.02
STAGE='32208dafb49da178b5466ffdbcc8aa137f8c3ffbd8f6df6e945e94c3d5d4eeda'


def run(steps):
    p=Path(FactorizedStage.step.__code__.co_filename)
    if sha256(p.read_bytes()).hexdigest()!=STAGE:
        raise ArithmeticError('Use the independently archived factorized stage')
    k=build(2,receiving_n=SHELLS); n=k.nq
    if n!=SHELLS or len(k.qphi)!=318056:
        raise ArithmeticError('Preserve the independently admitted G480 event geometry')
    y0=daughter_seed(k,.99)
    y=np.r_[np.zeros(n),y0]
    cold=k.qphi<.001
    s=float(np.sum((k.rateprefactor*k.parent_fermi*expit(k.qchi/.99))[cold]))
    err=s/spontaneous(.99,.001)-1.
    if abs(err)>3e-5:
        raise ArithmeticError('Screen unchanged')
    type_gate=k.gate()
    a=FactorizedStage(k); original=Stage(k)
    h=AGE/steps
    checks=[]
    for f,h0 in [(y,h),(np.r_[np.full(n,.01),np.linspace(.05,.95,n)],1e-3)]:
        u,e,g,d=original.step(f,h0);v,ee,gg,dd=a.step(f,h0)
        bare=float(np.max(abs(u-v)/np.maximum(1.,abs(u))))
        gross=max(abs(e-ee),abs(g-gg),abs(d-dd))/g
        if max(bare,gross)>1e-10:
            raise ArithmeticError('G480 local step agreement fails')
        checks.append([bare,gross,d/g])
    del original
    E=G=L=0.
    T=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q]
    for _ in range(steps):
        u,e,g,l=a.step(y,h)
        v,ee,gg,ll=a.step(u,h)
        y=(y+v)*.5
        E+=.5*h*(e+ee);G+=.5*h*(g+gg);L+=.5*h*(l+ll)
    nb=float(np.dot(k.phi_volume,y[:n]))
    nc=float(np.dot(k.chi_volume,y[n:]-y0))
    static=np.r_[np.zeros(n),y0]
    e_diff=abs(np.dot(T,y-static)-E)/G
    n_diff=abs(nb/nc-1.)
    if max(n_diff,e_diff)>2e-8:
        raise ArithmeticError('Paired number and independently accumulated energy must agree')
    return dict(scope='Independent late G480 resolution point, not continuum convergence.',
        receiving_shells=n,qE_order=2,positive_events=len(k.qphi),cold_source_relative_error=err,
        static_gates=type_gate,stage_sha256=STAGE,stage_direct_local_checks=checks,
        flow=dict(seed=.99,n_steps=steps,tGamma=AGE,n_generated=nb,relative_energy_reclosure=e_diff,
            paired_number_relative_error=n_diff,integrated_gross_energy_removed_fraction=L/G,terminal_state=y.tolist()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000))
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
