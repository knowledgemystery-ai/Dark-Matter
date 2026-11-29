"""Replay the original capacity stage at its independently admitted G360 receiver."""
import argparse
import json

from one_to_two_q_first_receiving_flow import run


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000))
    x=p.parse_args()
    print(json.dumps(run(360,x.steps),indent=2,allow_nan=False))
