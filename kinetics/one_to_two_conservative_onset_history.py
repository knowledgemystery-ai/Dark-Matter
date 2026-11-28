"""Continue exact 0.01 saved states on the same time mesh; no physical onset inference."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_capacity_limiter import Stage
from one_to_two_entropy_event_trial import model
from one_to_two_entropy_split_angle import geom, quadrature, reset
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build, run as q_gate

SHA={'qE2':'63f60b7f1172bde9fde6d88d8be3e102905c6969c6f2a817ea1d8904fbb5599f','split240':'b2224f0fa2cd859ae5afd7635aff48292dac77af9dd21234445392ee6b118b21'}
BASE_AGE=.01
INCREMENT=.01
STEPS=8000
OUTPUT_EVERY=100
SEED=.99
THRESHOLDS=(.1,.5,.9)


def run(family,source):
    b=gzip.decompress(source.read_bytes())
    if sha256(b).hexdigest()!=SHA[family]:
        raise ArithmeticError('Exact archived fixed-geometry terminal state is required')
    src=json.loads(b)
    if family=='qE2':
        k=build(2)
        if q_gate(2)!=src['geometry']:
            raise ArithmeticError('Archived q-first geometry changed')
        f=src['flow']
    else:
        k=reset(model(2),*quadrature(2));f=src['finite_flow']
        if src['split']!=geom(k) or src['static_gate']!=k.gate():
            raise ArithmeticError('Archived split angular geometry changed')
    if (f['grid_index'],f['seed'],f['tGamma'],f['n_steps'])!=(2,SEED,BASE_AGE,STEPS):
        raise ArithmeticError('Same fixed geometry, seed and time grid required')
    y=np.asarray(f['terminal_state']);n=k.nq;s0=daughter_seed(k,SEED)
    if y.shape!=(2*n,) or not np.isfinite(y).all() or min(y)<0 or max(y[n:])>1:
        raise ArithmeticError('Initial saved state must be physical')
    A=Stage(k);h=INCREMENT/STEPS
    w=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q]
    e0=np.dot(w,y);etr=gross=limited=0.
    def record(j):
        p=y[:n]*k.phi_volume
        no=float(np.sum(p));inc=float(np.dot(y[n:]-s0,k.chi_volume))
        if abs(no-inc)>2e-8*max(no,1e-100):
            raise ArithmeticError('Paired number income at sampled state failed')
        return dict(step=j,tGamma=BASE_AGE+j*h,generated=no,
                    cold_fraction=float(np.dot(p,k.avg_q<.1)/no),
                    cold_absolute_number=float(np.dot(p,k.avg_q<.1)),
                    mean_q=float(np.dot(p,k.avg_q)/no))
    rows=[record(0)]
    for j in range(1,STEPS+1):
        p,e,g,l=A.step(y,h)
        z,e0t,g0,l0=A.step(p,h)
        y=(y+z)/2
        etr+=.5*h*(e+e0t);gross+=.5*h*(g+g0);limited+=.5*h*(l+l0)
        if j%OUTPUT_EVERY==0:rows.append(record(j))
    de=float(np.dot(y,w)-e0)
    err=abs(de-etr)/max(gross,1e-100)
    if err>2e-8:raise ArithmeticError('Independent continuation energy ledger failed')
    brackets=[]
    for s in THRESHOLDS:
        i=next((i for i,v in enumerate(rows) if v['cold_fraction']>=s),None)
        brackets.append(dict(cold_threshold=s,first_equal_or_above_sample_age=None if i is None else rows[i]['tGamma'],
             previous_sample_age=None if i is None or not i else rows[i-1]['tGamma']))
    return dict(scope='First sampled crossing only; fixed receiving chart and finite laboratory interval, not physical ignition.',
                family=family,source_sha256=SHA[family],matched_clock=[BASE_AGE,BASE_AGE+INCREMENT,h],
                relative_gross_limiter=limited/max(gross,1e-100),energy_reclosure=err,
                thresholds=brackets,history=rows,terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('family',choices=tuple(SHA));p.add_argument('source',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
