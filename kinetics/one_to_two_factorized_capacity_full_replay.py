"""From the same early archived state to the exact archived final endpoint."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_fixed_bath_late_rate_budget import SOURCE, exact_terminal
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build


def run(results):
    k=build(2);starts=SOURCE['qE2'];n=k.nq
    ya,early=exact_terminal(results,starts[0],.01,8000)
    goal,late=exact_terminal(results,starts[1],.02,16000)
    A=FactorizedStage(k);y=ya.copy();en=gross=limited=0.;h=1.25e-6;steps=8000
    t=perf_counter()
    for i in range(steps):
        u,e,g,l=A.step(y,h)
        z,ee,gg,ll=A.step(u,h)
        y=(y+z)/2.
        en+=.5*h*(e+ee);gross+=.5*h*(g+gg);limited+=.5*h*(l+ll)
    dt=perf_counter()-t
    v=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q]
    N=float(np.dot(k.phi_volume,y[:n])); old=float(np.dot(k.phi_volume,goal[:n]))
    count=abs(float(np.dot(k.chi_volume,y[n:]-daughter_seed(k,.99)))-N)/N
    ledger=abs(float(np.dot(v,y-ya))-en)/gross
    ne=abs(N/old-1.)
    distance=float(np.max(abs(y-goal)/np.maximum(1.,abs(goal))))
    if max(count,ledger)>2e-8 or max(ne,distance)>2e-10:
        raise ArithmeticError('Exact archived endpoint or continuation ledgers fail')
    return dict(scope='Full .01-to-.02 finite endpoint continuation on q/E G180. Same event rule, arithmetic reorder only.',
                initial_archive_sha256=early,accepted_terminal_archive_sha256=late,
                stage_source_sha256=sha256(Path(FactorizedStage.step.__code__.co_filename).read_bytes()).hexdigest(),
                steps=steps,step_width=h,generated=N,generated_relative_difference=ne,
                normalized_terminal_distance=distance,energy_budget_relative_to_gross=ledger,
                paired_count_relative_error=count,integrated_limiter_fraction=limited/gross,elapsed_wall_seconds=dt,
                terminal_state=y.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
