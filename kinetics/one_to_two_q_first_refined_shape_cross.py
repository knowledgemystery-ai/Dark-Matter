"""Compare fixed G480 and tapered G285 at the identical accepted later clock."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_cold_refinement import adapt
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_gibbs_reference import resolve
from one_to_two_q_first_local_cold_clock import chart
from one_to_two_q_first_refined_distribution_bounds import shells, cdf_bounds, fractional_cdf, gap, wav
from one_to_two_q_first_receiving_flow_receipt import rd
from one_to_two_partial_burst_control import daughter_seed

D='2026-11-29'
U='178a73ee85ec6300e53393167e3962a13d208254b815caf543a7c0c677d69e58'
T='ab74dc29c55c1b656473c298f0dc788fc0016484d7f95bfaace7e195f736017b'


def run(results):
    rows=[];S=[]
    for name,d,k,stem in (('uniform',U,build(2,receiving_n=480),'s480'),('taper',T,adapt(4,True,42),'taper285')):
        a,_=rd(results/f'one-to-two-q-first-refined-{name}-{D}.json',d)
        v,h=rd(results/f'q-first-refined-{name}-{D}/{stem}-n16000.json.gz',a['records'][-1]['raw_sha256'])
        x=v['flow'];y=np.asarray(x['terminal_state'])
        if (x['tGamma'],x['n_steps'],x['seed'],k.nq)!=(.02,16000,.99,a['receiving_shells']):
            raise ArithmeticError('Exact later admitted dates only')
        kshape=shells(y,k);S.append(kshape)
        rows.append(dict(receivers=k.nq,raw_sha256=h,number=kshape[-1],
             cold_chart_slopes=chart(k,y,k.nq)['cuts'],
             stationary=resolve(k,y,daughter_seed(k,.99))))
    out=[]
    for q in (.0007,.001,.0013,.002,.003,.1):
        x,y=[cdf_bounds(q,s) for s in S]
        out.append(dict(q=q,g480=list(x),taper=list(y),support_gap=float(gap(x,y)),
                        fractional=[fractional_cdf(q,s) for s in S]))
    return dict(scope='Fixed parent only: support-only normalized transport bounds, local rates and stationary control, not continuum.',
                exact_input=[U,T],cases=rows,support_cuts=out,transport_W1_bounds=wav(*S))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
