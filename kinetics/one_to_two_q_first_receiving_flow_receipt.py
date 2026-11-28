"""Validate the finite q-first later receiving-grid refinement without a spatial pass assumption."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build

LATE='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'
PROBE='e754a925a31caa4323fe4128f44a93b7b0e41aca38ecb59dfe808148dc009c8c'
CUTS=(.001,.003,.01,.1)


def rd(p,h=None):
    b=p.read_bytes()
    if p.suffix=='.gz':b=gzip.decompress(b)
    j=sha256(b).hexdigest()
    if h is not None and h!=j:raise ArithmeticError('Original archived comparison changed')
    return json.loads(b),j


def measures(k,step,x,h):
    y=np.asarray(x['terminal_state']);n=k.nq
    if (y.shape!=(2*n,) or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all()
          or (x['seed'],x['n_steps'],x['tGamma'])!=(.99,step,.02)):
        raise ArithmeticError('Wrong case identity or nonphysical accepted terminal vector')
    p=y[:n]*k.phi_volume
    N=float(np.sum(p));v=float(np.dot(k.chi_volume,y[n:]-daughter_seed(k,.99)))
    if abs(N/x['n_generated']-1)>2e-14 or max(abs(N-v)/N,x['relative_energy_reclosure'])>2e-8:
        raise ArithmeticError('Original finite exact number/energy ledger changed')
    lo,hi=k.edges[:-1],k.edges[1:]
    fractions=[float(np.dot(p,np.maximum(np.minimum(hi,q)**3-lo**3,0)/(hi**3-lo**3))/N) for q in CUTS]
    return dict(step_count=step,generated=N,fractional_shell_cumulative_shares=fractions,
                mean_q=float(np.dot(p,k.avg_q)/N),gross_energy_limited=x['integrated_gross_energy_removed_fraction'],raw_sha256=h)


def run(root,proven,proven_archive,static,packed=False):
    a,_=rd(proven,LATE);f,_=rd(static,PROBE)
    z=[]
    for shell in (150,180,240):
        k=model(2) if shell==180 else build(2,receiving_n=shell)
        x=next(c for c in f['receiving_shell_comparison'] if c['receiving_shells']==shell)
        if not x['passes_3e_minus_5_cold_source_screen']:
            raise ArithmeticError('Use originally selected static accepted grid ladder')
        cases=[]
        for j,step in enumerate((8000,16000)):
            if shell==180:
                v,h=rd(proven_archive/f'qE2-{step}.json.gz',a['results'][0]['records'][j]['raw_sha256'])
            else:
                v,h=rd(root/(f's{shell}-n{step}.json'+('.gz' if packed else '')))
                if (v['receiving_shells']!=shell or v['qE_order']!=2 or v['positive_events']!=x['positive_qE_samples']
                   or v['cold_source_relative_error']!=x['initial_cold_source_rel_error'] or v['static_gates']!=x['static_moment_gates']):
                    raise ArithmeticError('Do not mix unobserved or nonmatching receiving grids')
            cases.append(measures(k,step,v['flow'],h))
        z.append(dict(receiving_shells=shell,old_static_receiving_probe_sha256=PROBE,clocks=cases,
                       relative_number_timestep_change=abs(cases[0]['generated']/cases[1]['generated']-1)))
    r=[y['clocks'][-1]['generated'] for y in z]
    return dict(scope='Receiving-shell refinement with identical fixed-bath physics, endpoint .02 and q-first order per piece. Fixed q comparisons use constant occupation inside each shell, not continuous reconstruction.',
                q_cuts=list(CUTS),exact_original_late_reference_sha256=LATE,relative_number_grid_spread=1-min(r)/max(r),charts=z)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for f in ('root','proven','proven_archive','static'):p.add_argument(f,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
