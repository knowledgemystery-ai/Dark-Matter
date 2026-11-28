"""Diagnostic no-stimulation trajectory, retaining all inverse and Pauli terms."""
import argparse
import json

import numpy as np

from one_to_two_entropy_event_capacity_limiter import Stage
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build, run as q_gate


class QuietAdapter:
    def __init__(self,k):self.k=k
    def __getattr__(self,n):return getattr(self.k,n)
    def event(self,y):return self.k.event(y,False)


def run(steps):
    k=build(2);audit=q_gate(2);a=Stage(QuietAdapter(k))
    n=k.nq;seed=daughter_seed(k,.99)
    y=np.r_[np.zeros(n),seed];v=np.r_[k.phi_volume,k.chi_volume]*np.tile(k.avg_q,2)
    start=np.dot(v,y);g=E=lim=0.;h=.02/steps
    out=[]
    for i in range(1,steps+1):
        p,e,s,l=a.step(y,h)
        r,e2,s2,l2=a.step(p,h)
        y=(y+r)/2
        E+=.5*h*(e+e2);g+=.5*h*(s+s2);lim+=.5*h*(l+l2)
        if i in (steps//2,steps):
            m=k.phi_volume*y[:n];N=float(m.sum())
            C=float(np.dot(k.chi_volume,y[n:]-seed))
            closure=float(abs(E-(np.dot(v,y)-start))/max(g,1e-100))
            if abs(C-N)>2e-8*N or closure>2e-8 or min(y)<0 or max(y[n:])>1:
                raise ArithmeticError('Quiet diagnostic capacity, independent energy or paired increment failure')
            out.append(dict(tGamma=.01 if i<steps else .02,generated=N,
                            cold_absolute=float(np.sum(m[k.avg_q<.1])),
                            cold_fraction=float(np.sum(m[k.avg_q<.1])/N),
                            energy_reclosure=closure,gross_limited=lim/max(g,1e-100)))
    return dict(scope='Numerical no-stimulation control only, not a second physical collision model.',
                receiving_shells=n,seed=.99,steps=steps,matched_geometry=audit,observed=out,terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('steps',type=int,choices=(4000,8000))
    print(json.dumps(run(p.parse_args().steps),indent=2,allow_nan=False))
