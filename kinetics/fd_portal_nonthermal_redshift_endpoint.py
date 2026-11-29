"""Separate later momentum redshift from collision history at a common readout."""
import argparse,gzip,json
from pathlib import Path
import numpy as np
from fd_portal_nonthermal_endpoint_velocity import run


def _raw(file):
    x=file.read_bytes()
    return json.loads(gzip.decompress(x) if file.suffix=='.gz' else x)


def audit(early,late):
    e,l=map(_raw,(early,late))
    for label in ('eos_sha256','restart_sha256','columns','pair_orders','elastic_order',
                  'radial','segments','q_max','interpolation','multipliers'):
        if e[label]!=l[label]:
            raise ValueError(f'Require matched {label}')
    if e['stop_visible_chart_temperature']!=.0098 or l['stop_visible_chart_temperature']!=.0085:
        raise ValueError('Expected archived 9.8 and 8.5 MeV endpoint states')
    for label in ('comoving_pivots','control_volume','reference_grid_occupation','fermion_mass',
                  'initial_eta','dark_chart_D0'):
        if e['endpoint_profile'][label]!=l['endpoint_profile'][label]:
            raise ValueError(f'Changed initial/reference input {label}')
    x=l['endpoint_profile']['terminal_expansion']
    E=run(early)
    Z=run(early,reference_expansion=x)
    F=run(late)
    if Z['free']!=F['free']:
        raise ArithmeticError('The independent common-readout baselines do not match')
    fb=lambda o,k: np.asarray(o[k])
    ef,ez,el=(fb(o,'finite_increment') for o in (E,Z,F))
    t=(fb(E,'free')+ef,fb(Z,'free')+ez,fb(F,'free')+el)
    nc=np.asarray(l['finite_at_original_checkpoint'][0]['original_observables'])
    oc=np.asarray(e['finite_at_original_checkpoint'][0]['original_observables'])
    np.testing.assert_array_equal(nc,oc)
    s={'early_actual':E,'early_only_redshifted':Z,'late_actual':F}
    return dict(scope='Matched retained fermion redshift/collision comparison; no spectator scalar pressure.',cases=s,
                total_redshift_only_relative=((t[1]-t[0])/t[0]).tolist(),
                total_late_collision_relative_at_common_scale=((t[2]-t[1])/t[1]).tolist(),
                retained_late_collision_relative_to_earlier_retained=((el-ez)/ez).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('early',type=Path)
    p.add_argument('late',type=Path)
    print(json.dumps(audit(**vars(p.parse_args())),indent=2,allow_nan=False))
