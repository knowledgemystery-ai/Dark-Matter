"""Two independent finite geometries at a prospective later comparison age."""
import argparse
import json

from one_to_two_entropy_event_capacity_limiter import run as advance
from one_to_two_entropy_event_trial import model
from one_to_two_entropy_split_angle import geom, quadrature, reset
from one_to_two_q_first_geometry_fixture import build, run as q_gate


def run(kind,steps):
    if kind=='qE2':
        proof=q_gate(2)
        k=build(2)
    elif kind=='split240':
        mu,w=quadrature(2)
        k=reset(model(2),mu,w)
        proof=dict(geometry=geom(k),static_gate=k.gate())
    else:raise ValueError(kind)
    return dict(family=kind,amplitude_seed=.99,matched_tGamma=.02,static_receipt=proof,
                flow=advance(2,.99,steps,age=.02,kernel_override=k))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('family',choices=('qE2','split240'))
    p.add_argument('steps',type=int,choices=(8000,16000));a=p.parse_args()
    print(json.dumps(run(a.family,a.steps),indent=2,allow_nan=False))
