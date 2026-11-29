"""Finite cross-control for the chart-adapted receiving comparisons."""
import argparse
import json

from one_to_two_entropy_event_capacity_limiter import run as advance
from one_to_two_q_first_frozen_node_probe import event_digest, project
from one_to_two_q_first_geometry_fixture import build

ANCHOR_SHA = 'fbe58d5c70d97e033860390a9fc969216978b0176653b23795c75898f9824fbf'


def run(steps):
    anchor=build(2,receiving_n=240)
    k=project(anchor,150)
    if k.nq!=150 or event_digest(k)!=ANCHOR_SHA or len(k.wp)!=81046:
        raise ArithmeticError('Preserve exact archived G240 events on G150 receivers')
    return dict(scope='Change receiving only relative to G240, not physics. At G150 directly compare with its own q/E integration nodes.',
                receiving_shells=150, anchor_shells=240, exact_event_sha256=ANCHOR_SHA, positive_events=len(k.wp),
                static_gates=k.gate(), flow=advance(2,.99,steps,age=.02,kernel_override=k))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000))
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
