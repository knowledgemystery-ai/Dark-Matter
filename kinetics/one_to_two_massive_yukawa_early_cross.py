"""Locate a first *sampled* shared-clock count reversal, not a physical onset."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_massive_donor_adapted_grid import AdaptedMass
from one_to_two_massive_donor_event_stage import M,Trial
from one_to_two_massive_yukawa_clocks import spin_trace
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build

END=.0005
SAMPLES=100


def run(shells,steps):
    if steps%SAMPLES:raise ValueError('Exact matched sampled clocks')
    ks=(build(2,receiving_n=shells),Trial(.9*M) if shells==180 else AdaptedMass(shells,2))
    A=[FactorizedStage(k) for k in ks]
    source=[np.r_[np.zeros(shells),daughter_seed(ks[0],.99)],ks[1].seed()]
    y=[z.copy() for z in source]
    w=[1.,spin_trace(.9,'scalar')['width_ratio']]
    h=END/steps
    E=np.zeros(2);G=E.copy();L=E.copy()
    phi=[k.phi_volume for k in ks]
    chi=[k.chi_volume for k in ks]
    eng=[np.r_[k.phi_volume*k.avg_q,k.chi_volume*(k.avg_q if i==0 else k.chi_energy)]
         for i,k in enumerate(ks)]
    initial=[float(np.sum(ks[i].event(y[i])[0])*w[i])
             for i in range(2)]
    if not initial[1]<initial[0]:raise ArithmeticError('Initial shared-clock slope reversal must be visible')
    records=[]
    for j in range(1,steps+1):
        for i,k in enumerate(ks):
            dt=h*w[i]
            u,g,a0,l=A[i].step(y[i],dt);v,g2,a2,l2=A[i].step(u,dt)
            y[i]=(y[i]+v)/2
            E[i]+=.5*dt*(g+g2);G[i]+=.5*dt*(a0+a2);L[i]+=.5*dt*(l+l2)
        if j%(steps//SAMPLES)==0:
            counts=[float(phi[i]@y[i][:shells]) for i in range(2)]
            diffs=[max(abs((y[i][shells:]-source[i][shells:])@chi[i]-counts[i]),
                  abs((y[i]-source[i])@eng[i]-E[i]))/G[i] for i in range(2)]
            if max(diffs)>2e-8 or max(L/G)>1e-8 or min(counts)<=0:
                raise ArithmeticError('Require positive conserved and limiter-independent early trajectories')
            records.append(dict(clock=j*h,counts=counts,ratio=counts[1]/counts[0],
                                gross_count_or_energy_residual=max(diffs)))
    idx=next((i for i,r in enumerate(records) if r['ratio']>1),None)
    bracket=[records[idx-1],records[idx]] if idx is not None and idx>0 else []
    if not bracket:
        raise ArithmeticError('No interior first sampled sign change in declared interval')
    ident={q.name:sha256(q.read_bytes()).hexdigest() for q in map(Path,
           (__file__,FactorizedStage.step.__code__.co_filename,build.__code__.co_filename,
           type(ks[1]).__init__.__code__.co_filename,spin_trace.__code__.co_filename))}
    return dict(scope='An early sampled finite held-bath laboratory count comparison, pure scalar Yukawa only.',
                receiving_shells=shells,steps=steps,physical_reference_width_ratio=w[1],
                first_sampled_crossing_bracket=bracket,initial_rates=initial,
                event_counts=[len(k.wp) for k in ks],source_sha256=ident,records=records)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('shells',type=int,choices=(180,240));ap.add_argument('steps',type=int,choices=(800,1600))
    print(json.dumps(run(**vars(ap.parse_args())),indent=2,allow_nan=False))
