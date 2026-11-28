"""A separate finer integration of the same narrow held tangent and interval forms."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from fd_portal_entropy_held_cap_envelope import convert
from fd_portal_entropy_joint_matrix_margin import exact_forms, DATE, MATRIX_SHA
from fd_portal_entropy_minimum_slew_budget import integrate

NEW=(1,10,1e-5,9)
ENVELOPE='8a2ce3fcd87b816740f7b99ccca9350d330e86f5feb13e573fb91c867bdf2801'
INVERSE='1e313cf1e6190c559140e5a1aa604b422846d5244a5301dc906ba2c9784054aa'


def evaluate(rows,x,rho):
    E,P=exact_forms([v['normalized_reference_form'] for v in rows],
                    [v['normalized_interval_excess_forms'] for v in rows])
    passed=[]; margin=[]
    for e,p in zip(E,P,strict=True):
        k=[[e[i][j]-sum(v*R[i][j] for v,R in zip(x,p,strict=True))+(rho if i==j else 0)
            for j in range(2)] for i in range(2)]
        a,b,c,d=k[0][0],k[0][1],k[1][0],k[1][1]
        off=(b+c)/2
        det=a*d-off*off
        passed.append(dict(strict=max(a,d)<0 and det>0,determinant=det,
                           both_diagonal_entries=[a,d]))
        margin.append(float(-eigvalsh(np.array([[a,off],[off,d]],dtype=float))[-1]))
    return dict(required_margin=rho,exact_fixed_controls=x,additional_displayed_margin=margin,
                independently_verified_strict_certificate_by_view=passed)


def finish(baseline,third,envelope,inverse):
    old,env,inv=[json.loads(t) for t in (baseline,envelope,inverse)]
    if [sha256(x).hexdigest() for x in (baseline,envelope,inverse)]!=[MATRIX_SHA,ENVELOPE,INVERSE]:
        raise ArithmeticError('The original published two matrix rows and both prior control receipts are mandatory')
    X=old['rows']
    (Y,)=third['rows']
    if ([third[j] for j in ('edges','input_sha256','table_input_sha256','area_budget_multiplier')]
            !=[old[j] for j in ('edges','input_sha256','table_input_sha256','area_budget_multiplier')]
            or any(t['exact_binary_widths']!=Y['exact_binary_widths'] for t in X)):
        raise ArithmeticError('Must refine only the common held numerical integration')
    H,R=[np.asarray(Y[t]) for t in ('normalized_reference_form','normalized_interval_excess_forms')]
    drift=[]
    for a in X:
        h,r=[np.asarray(a[t]) for t in ('normalized_reference_form','normalized_interval_excess_forms')]
        drift.append([float(np.linalg.norm(H-h,2)),*[float(np.linalg.norm(T-S,2)) for T,S in zip(R,r,strict=True)]])
    if max(max(t) for t in drift)>1e-6:
        raise ArithmeticError('A greatly discrepant new numerical matrix integration cannot be silently joined')
    cap14,cap16=[[F(x) for x in next(k for k in env['exact_knots'] if F(k['cap'])==c)['anchor']] for c in (14,16)]
    opt=list(map(F,inv['strict_shared_control']))
    tests=[]
    for name,x in zip(('cap14','cap16','earlier_minimum_cap_witness'),(cap14,cap16,opt),strict=True):
        z=evaluate([*X,Y],x,F('1e-6'))
        if not all(k['strict'] for k in z['independently_verified_strict_certificate_by_view'][:2]):
            raise ArithmeticError('The previous two held matrix certificates must reproduce')
        tests.append(dict(profile=name,**z))
    return convert(dict(scope='Independent refined held-time and finite-difference matrix calculation on the same finite two-column example. Fixed earlier clock profiles are not retuned, and any new strict-margin failure is retained explicitly. Not proof of continuum accuracy or physical dynamics.',
                old_matrix_sha256=MATRIX_SHA,clock_envelope_sha256=ENVELOPE,prior_minimum_cap_sha256=INVERSE,
                numeric_settings=dict(time_tangent_samples_per_original_segment=NEW[1],
                                      thermodynamic_difference_step=NEW[2],
                                      local_gauss_order=NEW[3]),
                matrix_component_spectral_distance_to_two_prior_views=drift,
                third_view=third,tests=tests))


def run(eos,root,baseline,envelope,inverse):
    B,E,I=map(Path.read_bytes,(baseline,envelope,inverse))
    return finish(B,integrate(eos,root,[NEW]),E,I)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('eos','root','baseline','envelope','inverse'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
