"""Independent dynamic geometry pilot; same physical model and receiving shells."""
import argparse
import json

from one_to_two_entropy_event_capacity_limiter import run as advance
from one_to_two_q_first_geometry_fixture import build, run as gate


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('order',type=int,choices=(1,2,3));p.add_argument('steps',type=int,choices=(4000,8000))
    a=p.parse_args()
    y=gate(a.order)
    x=advance(2,.99,a.steps,age=.01,kernel_override=build(a.order))
    print(json.dumps(dict(geometry=y,flow=x),indent=2,allow_nan=False))
