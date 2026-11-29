"""Audit independently admitted tapered or uniformly refined finite trajectories."""
import argparse
import json
from pathlib import Path

from one_to_two_q_first_cold_refinement import adapt, event_digest
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import CUTS, PROBE, measures, rd

BASE='f56068612c53e1f2b30df7ca89a58f78e01c63f25bb49970cf7d35b0220f261a'
STATIC='e63b5123da93d4635d978b6f1463078b8542b0414b2ecf978900fc913cd6ad31'
STAGE='32208dafb49da178b5466ffdbcc8aa137f8c3ffbd8f6df6e945e94c3d5d4eeda'


def run(kind,root,admission_path,original,packed=False):
    grid,_=rd(original,BASE)
    baseline=grid['charts'][-1]['clocks'][-1]
    fixed=kind=='taper'
    if fixed:
        z,_=rd(admission_path,STATIC)
        check=next(x for x in z['comparison'] if (x['cold_strength'],x['extra_warm_shells'])==(4,42))
        k=adapt(4,True,42);prefix='taper285';n=285
        if (check['receiving_shells'],check['event_digest'])!=(k.nq,event_digest(k)):
            raise ArithmeticError('Admitted chart receipt must be authentic')
    else:
        z,_=rd(admission_path,PROBE)
        check=next(x for x in z['receiving_shell_comparison'] if x['receiving_shells']==480)
        k=build(2,receiving_n=480);prefix='s480';n=480
        if not check['passes_3e_minus_5_cold_source_screen'] or k.nq!=n:
            raise ArithmeticError('Exact G480 static screen required')
    records=[]
    for step in (8000,16000):
        f=root/(f'{prefix}-n{step}.json'+('.gz' if packed else ''))
        a,d=rd(f)
        if a['receiving_shells']!=n or a['stage_sha256']!=STAGE:
            raise ArithmeticError('Known stage source and exact receiver required')
        if fixed:
            if ((a['cold_subdivision_strength'],a['added_warm_shells'],a['static_sha256'],a['direct_event_sha256'])
                    !=(4,42,STATIC,check['event_digest'])):
                raise ArithmeticError('Unexpected tapered flow identity')
        else:
            if ((a['qE_order'],a['positive_events'],a['static_gates'],a['cold_source_relative_error'])
                    !=(2,check['positive_qE_samples'],check['static_moment_gates'],check['initial_cold_source_rel_error'])
                    or any(max(v[:2])>1e-10 for v in a['stage_direct_local_checks'])):
                raise ArithmeticError('Uniform fine chart did not pass admission and local stage equivalence')
        records.append(measures(k,step,a['flow'],d))
    x,y=records
    return dict(scope='Finite refined receiver only, no continuum or physical conclusion.',
                kind=kind,receiving_shells=n,exact_original_150_180_240_receipt=BASE,cuts=list(CUTS),records=records,
                relative_timestep_change=abs(x['generated']/y['generated']-1.),
                relative_difference_from_adapted_G240=y['generated']/baseline['generated']-1.,
                differences_from_adapted_G240_fractions=[a-b for a,b in zip(y['fractional_shell_cumulative_shares'],baseline['fractional_shell_cumulative_shares'],strict=True)])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('kind',choices=('taper','uniform'))
    for n in ('root','admission_path','original'):p.add_argument(n,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
