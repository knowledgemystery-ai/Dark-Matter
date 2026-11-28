"""Compare a separate receiving-shell ladder at the same finite later fixed-bath clock."""
import argparse
import json

import numpy as np
from scipy.special import expit

from one_to_two_entropy_event_capacity_limiter import run as flow
from one_to_two_q_first_frozen_seed import spontaneous
from one_to_two_q_first_geometry_fixture import build


def run(shells,steps):
    k=build(2,receiving_n=shells)
    if k.nq!=shells:raise ArithmeticError('Exact selected receiving chart required')
    e=k.qphi<.001
    raw=k.parent_fermi*expit(k.qchi/.99)*k.rateprefactor
    cold=float(np.sum(raw[e]));tar=spontaneous(.99,.001)
    err=cold/tar-1
    if abs(err)>3e-5:raise ArithmeticError('Do not weaken the prospective static cold-source screen')
    gate=k.gate()
    y=flow(2,.99,steps,age=.02,kernel_override=k)
    if len(y['terminal_state'])!=2*shells:
        raise ArithmeticError('Terminal receiving grid altered')
    return dict(scope='Actual receiving-shell refinement on fixed physical model and q-first integration rule. Not a saturation or cosmological result.',
                receiving_shells=shells,qE_order=2,positive_events=len(k.qphi),
                cold_source_relative_error=err,static_gates=gate,flow=y)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('shells',type=int,choices=(150,240))
    p.add_argument('steps',type=int,choices=(8000,16000))
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
