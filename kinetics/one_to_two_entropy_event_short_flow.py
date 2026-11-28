"""Short convex RK2 check of the separate entropy-event operator, not a full burst."""
import argparse
import json

import numpy as np

from one_to_two_entropy_event_trial import model
from one_to_two_partial_burst_control import daughter_seed


def solve_short(k,xi,steps,end=1e-4):
    if steps<1 or end<=0: raise ValueError('Positive finite short schedule required')
    n=k.nq
    seed=daughter_seed(k,xi)
    y=np.r_[np.zeros(n),seed]
    w=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q]
    def valid(q):
        return np.all(np.isfinite(q)) and min(q)>=0 and max(q[n:])<=1
    initial_e=np.dot(y,w)
    t=0.; maximum=end/steps
    injected=0.; gross_integrated=0.
    accepted=0; rejected=0
    while t<end:
        h=min(maximum,end-t)
        R=k.rhs(t,y)
        a,b,_=k.event(y)
        while True:
            x=y+h*R
            if valid(x):
                u=x+h*k.rhs(t+h,x)
                if valid(u): break
            h*=.5;rejected+=1
            if h<end*1e-14:raise ArithmeticError('Positivity-limited trial could not advance')
        v,g,_=k.event(x)
        y=(y+u)/2
        injected+=.5*h*np.dot(k.parentE,a+v)
        gross_integrated+=.5*h*np.dot(k.parentE,b+g)
        if not valid(y):raise ArithmeticError('Only convex physical stages accepted')
        t+=h;accepted+=1
        if accepted>4*steps: raise ArithmeticError('Too many rejected or tiny stages')
    generated=float(np.dot(y[:n],k.phi_volume))
    charged=float(np.dot(y[n:]-seed,k.chi_volume))
    de=float(np.dot(y,w)-initial_e)
    num=abs(generated-charged)/max(generated,1e-100)
    ene=abs(de-injected)/max(gross_integrated,1e-100)
    if max(num,ene)>2e-8:raise ArithmeticError('Short time-integrated energy/count control failed')
    return dict(xi=xi,scheduled_steps=steps,actual_steps=accepted,rejections=rejected,age=t,n_phi=generated,
                cold_fraction=float(np.dot(y[:n]*k.phi_volume,(k.avg_q<.1))/generated),
                scalar_mean_q=float(np.dot(y[:n]*k.phi_volume,k.avg_q)/generated),
                number_increment_relative_defect=float(num),gross_energy_tracking_relative_defect=float(ene),
                injected_event_energy=float(injected),deposited_energy_change=de)


def run(g):
    k=model(g);k.gate()
    return dict(grid=g,scope='Short positive time flow tGamma=1e-4, candidate only; no burst or saturated outcome.',
                cases=[solve_short(k,xi,s) for xi in (0.,.99,1.) for s in (80,160)])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('grid',type=int,choices=(0,2))
    print(json.dumps(run(p.parse_args().grid),indent=2,allow_nan=False))
