"""Reuse the independently checked Gibbs and local cold diagnostics on admitted G360."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_gibbs_reference import resolve
from one_to_two_q_first_local_cold_clock import chart
from one_to_two_q_first_receiving_flow_receipt import rd

R='d7dde94c51db2b7adb4f19f7b1216607a07995a119c5f40b2d0e06732d1fe7b1'
D='2026-11-29'


def run(results):
    q,_=rd(results/f'one-to-two-q-first-receiving-finer-{D}.json',R)
    v,h=rd(results/f'q-first-receiving-finer-{D}/s360-n16000.json.gz',q['clocks'][-1]['raw_sha256'])
    x=v['flow']
    if (v['receiving_shells'],x['seed'],x['tGamma'],x['n_steps'])!=(360,.99,.02,16000):
        raise ArithmeticError('Use only exact accepted later G360 trajectory')
    k=build(2,receiving_n=360);s=np.asarray(x['terminal_state'])
    u=resolve(k,s,daughter_seed(k,.99));l=chart(k,s,360)
    return dict(scope='Independent stationary and instantaneous checks; no predicted maximum or continuum.',
                exact_g360_reference=R,raw_state_sha256=h,candidate_gibbs=u,local_cold_clock=l)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
