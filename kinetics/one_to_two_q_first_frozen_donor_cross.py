"""Replay the same q/E receiving grid while clamping daughter fermions."""
import argparse
import json

import numpy as np

from one_to_two_entropy_event_capacity_limiter import Stage
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build

XI=.99
AGE=.02


def run(steps):
    k=build(2)
    if k.nq!=180 or len(k.wp)!=45598:
        raise ArithmeticError('Same q/E order-two G180 event geometry as the full trajectory')
    g=k.gate()
    a=Stage(k)
    n=k.nq
    c=daughter_seed(k,XI)
    y=np.r_[np.zeros(n),c]
    E=G=L=0.
    exchanged_fermions=0.
    out=[]
    h=AGE/steps
    for i in range(1,steps+1):
        p,e,gross,l=a.step(y,h)
        delta1=p[n:]-c
        p[n:]=c
        r,ee,gg,ll=a.step(p,h)
        delta2=r[n:]-c
        r[n:]=c
        y=(y+r)*.5
        E+=h*(e+ee)*.5
        G+=h*(gross+gg)*.5
        L+=h*(l+ll)*.5
        exchanged_fermions+=float(np.dot(k.chi_volume,delta1+delta2))*.5
        if i==steps//2 or i==steps:
            m=y[:n]*k.phi_volume
            num=float(np.sum(m))
            if not np.array_equal(y[n:],c) or min(y)<0 or not(np.isfinite(y).all()):
                raise ArithmeticError('Full daughter clamp and valid scalar vector required')
            if abs(exchanged_fermions/num-1)>2e-8:
                raise ArithmeticError('Track fermion exchange with the artificial clamp')
            out.append(dict(tGamma=.01 if i==steps//2 else .02,generated=num,
                            scalar_mean_q=float(np.dot(m,k.avg_q)/num),
                            cold_shell_mean_fraction=float(m[k.avg_q<.1].sum())/num,
                            externally_removed_fermion_number=exchanged_fermions,
                            gross_energy_limiter_fraction=L/G,integrated_parent_energy=E))
    return dict(scope='External fixed-FD daughter clamp on the matched positive conservative stage; external fermion exchange means not a closed physical solver.',
                xi=XI,receiving_shells=n,positive_events=len(k.wp),steps=steps,
                original_gate=g,clocks=out,terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000))
    print(json.dumps(run(p.parse_args().steps),indent=2,allow_nan=False))
