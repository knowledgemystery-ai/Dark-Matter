"""Compare two equivalent finite stage formulas on exact archives and limiter fixtures."""
import argparse
import json
from pathlib import Path
import time

import numpy as np

from one_to_two_entropy_event_capacity_limiter import Stage
from one_to_two_entropy_event_trial import model
from one_to_two_entropy_split_angle import quadrature, reset
from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_fixed_bath_late_rate_budget import SOURCE, exact_terminal
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build


def suite(results,timing=False):
    obs=[]
    for family,refs in SOURCE.items():
        k=build(2) if family=='qE2' else reset(model(2),*quadrature(2))
        n=k.nq
        old,new=Stage(k),FactorizedStage(k)
        u=np.r_[np.zeros(n),daughter_seed(k,.99)]
        b1,_=exact_terminal(results,refs[0],.01,8000)
        b2,_=exact_terminal(results,refs[1],.02,16000)
        d=np.r_[np.maximum(b2[:n],.01),np.linspace(.05,.95,n)]
        trials=[('positive_empty_scalar',u,1.25e-6),('exact_early',b1,1.25e-6),
                ('exact_late',b2,1.25e-6),('late_large_step',b2,2e-3),
                ('mixed_capacity_heavy',d,1e-3)]
        for name,y,h in trials:
            a,E,G,D=old.step(y,h);c,e,g,d=new.step(y,h)
            diff=np.max(abs(a-c)/np.maximum(1.,abs(a)))
            aerr=max(abs(E-e),abs(G-g),abs(D-d))/G
            N0=np.dot(k.phi_volume,c[:n]-y[:n]);N1=np.dot(k.chi_volume,c[n:]-y[n:])
            ledger=float(abs(N0-N1)/(G*h))
            if max(diff,aerr,ledger)>1e-10 or min(c)<0 or max(c[n:])>1 or G<=0:
                raise ArithmeticError('Factorized stage failed original extents, closure or capacities')
            obs.append(dict(family=family,fixture=name,numerical_step=h,relative_difference=float(diff),
                           gross_normalized_energies=float(aerr),gross_scaled_paired_count_error=ledger,
                           limiter_activity=float(D/G)))
        for clock,v in ((.01,b1),(.02,b2)):
            def run(fn):
                y=v.copy()
                gross=energy=limited=0.
                h=1.25e-6
                for j in range(384):
                    u,e,g,d=fn.step(y,h)
                    z,e2,g2,d2=fn.step(u,h)
                    y=(y+z)/2
                    energy+=.5*h*(e+e2)
                    gross+=.5*h*(g+g2)
                    limited+=.5*h*(d+d2)
                nrho=float(np.dot(k.phi_volume,y[:n]-v[:n]))
                nferm=float(np.dot(k.chi_volume,y[n:]-v[n:]))
                reclosed=float(np.dot(np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q],y-v))
                if abs(nrho-nferm)>2e-8*abs(nrho) or abs(energy-reclosed)>2e-8*gross:
                    raise ArithmeticError('Independent paired-number or source-energy budget failed in the continuation')
                return y,nrho,energy,gross,limited
            y0,n0,e0,g0,l0=run(old)
            y1,n1,e1,g1,l1=run(new)
            dist=float(np.max(abs(y0-y1)/np.maximum(1.,abs(y0))))
            rel=abs(n1/n0-1.)
            diff=max(abs(e0-e1),abs(g0-g1),abs(l0-l1))/g0
            if max(dist,rel,diff)>1e-10:
                raise ArithmeticError('384-step continuation no longer matches original method')
            obs.append(dict(family=family,continuation_initial_tGamma=clock,continuation_steps=384,
                            relative_generated_increment_difference=rel,
                            relative_max_occupation_difference=dist,relative_gross_energy_difference=diff))
        if timing:
            durs=[]
            for repeat in range(4):
                res={}
                for label,fn in ([('old',old),('new',new)] if repeat%2 else [('new',new),('old',old)]):
                    t=time.perf_counter()
                    for _ in range(24):
                        fn.step(b2,1.25e-6)
                    res[label]=time.perf_counter()-t
                durs.append(res['old']/res['new'])
            obs.append(dict(family=family,spot_timing_old_over_new=durs,
                            median_spot_timing_old_over_new=float(np.median(durs))))
    return dict(scope='Finite capacity-step equivalence on balanced and limited fixtures. Floating-point accumulation is reordered, not bitwise identity or a new method.',assertions=obs)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path);p.add_argument('--timing',action='store_true')
    print(json.dumps(suite(**vars(p.parse_args())),indent=2,allow_nan=False))
