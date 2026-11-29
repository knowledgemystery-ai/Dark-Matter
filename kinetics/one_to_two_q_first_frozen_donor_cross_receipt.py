"""Verify the crossed intervention against exact evolving-daughter archives."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import rd

D='2026-11-28'
EARLY='f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82'
LATE='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'
CONTINUUM='6ea1dd34dda586bcbf0db6f40ba53a678c8450ac11d216edd49a93e103105fb6'


def run(root,earlier,later,continuous,packed=False):
    a,_=rd(earlier,EARLY); b,_=rd(later,LATE); c,_=rd(continuous,CONTINUUM)
    original={.01:a['comparisons'][1]['clocks'][-1]['generated'],
              .02:b['results'][0]['records'][-1]['n_generated']}
    exact={x['tGamma']:x['generated_T3'] for x in c['clocks']}
    k=build(2); seed=daughter_seed(k,.99);n=k.nq;gate=k.gate()
    cases=[]
    for step in (8000,16000):
        p=root/(f'frozen-G180-n{step}.json'+('.gz' if packed else ''))
        d,h=rd(p)
        q=np.asarray(d['terminal_state'])
        if ((d['xi'],d['receiving_shells'],d['positive_events'],d['steps'])!=(.99,180,45598,step)
              or d['original_gate']!=gate
              or q.shape!=(2*n,) or min(q)<0 or not np.isfinite(q).all() or not np.array_equal(q[n:],seed)):
            raise ArithmeticError('Matched G180 positive geometry and exact clamped donor required')
        v=d['clocks']
        if [x['tGamma'] for x in v]!=[.01,.02] or abs(np.dot(k.phi_volume,q[:n])/v[1]['generated']-1)>2e-14:
            raise ArithmeticError('Original scalar number does not reconstruct')
        obs=[]
        for x in v:
            t=x['tGamma']; number=x['generated']
            if not number>0 or not 0<=x['cold_shell_mean_fraction']<=1 or abs(x['externally_removed_fermion_number']/number-1)>2e-8:
                raise ArithmeticError('External donor number exchange does not close')
            obs.append(dict(tGamma=t,clamped_number=number,evolving_number=original[t],projected_to_evolving=number/original[t],
                            continuum_to_projected=exact[t]/number,cold_shell_mean_fraction=x['cold_shell_mean_fraction'],
                            measured_clamp_fermion_exchange=x['externally_removed_fermion_number'],
                            gross_energy_limiter_fraction=x['gross_energy_limiter_fraction']))
        cases.append(dict(steps=step,raw_sha256=h,clocks=obs))
    return dict(scope='Same G180 q/E nodes and stage with externally fixed donor only. Continuum-to-projected is a separate comparison, not a physical correction factor.',
                exact_early_sha256=EARLY,exact_late_sha256=LATE,exact_frozen_continuum_sha256=CONTINUUM,cases=cases,
                max_relative_timestep_number_change=max(abs(a['clamped_number']/b['clamped_number']-1.)
                    for a,b in zip(cases[0]['clocks'],cases[1]['clocks'],strict=True)))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('root','earlier','later','continuous'):p.add_argument(n,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
