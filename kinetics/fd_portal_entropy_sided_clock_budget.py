"""Compare clock-normalized metric excess and certify the two-side minimum cost."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from fd_portal_entropy_finite_rank_threshold import DATE, sym


def certify(H,R,S,durations,axis):
    a,b=np.asarray(durations)
    h,c=np.asarray(axis)
    if min(a,b)<=0. or not 0.<h<1. or not 0.<c<1.:
        raise ArithmeticError('Need positive clocks and two admissible single-side cuts')
    U,V=R/a,S/b
    eig=eigh(U,V,eigvals_only=True)
    diff=sym(H+R+S)
    if not 0.<eig[0]<1.<eig[1] or max(np.linalg.eigvalsh(diff))<=0.:
        raise ArithmeticError('Per-clock forms must cross, with a resolved unaltered gain')
    L,W=eigh(sym(diff-h*R))
    M=eigh(sym(diff-c*S),eigvals_only=True)
    scale=max(np.linalg.norm(H,2),np.linalg.norm(R+S,2))
    if (max(abs(L[-1]),abs(M[-1]))>3e-13*scale or max(L[0],M[0])>=-1e-6*scale):
        raise ArithmeticError('Both observed axis thresholds must be numerically neutral')
    v=W[:,-1]
    u,z=float(v@U@v),float(v@V@v)
    # A feasible pair must remove at least v^T (H+R+S) v
    # from this fixed direction. Since u>z, its clock budget must be
    # at least that deficit/u, and the hot-only neutral solution saturates it.
    if not u>z>0.:
        raise ArithmeticError('Hot-only endpoint does not certify a cheapest direction')
    cost=float(v@diff@v/u)
    if abs(cost/(a*h)-1.)>3e-11 or not a*h<b*c:
        raise ArithmeticError('Supporting-direction lower bound failed to meet feasible cost')
    return dict(hot_over_cool_directional_per_clock_ratio_extrema=eig.tolist(),
                neutral_hottest_only_and_coolest_only_cut_fractions=[float(h),float(c)],
                hot_then_cool_axis_costs=[float(a*h),float(b*c)],
                hot_only_cost_relative_to_cool_only=float(a*h/(b*c)),
                lower_bound_from_supporting_direction=cost,
                supporting_direction_hot_over_cool_per_clock=u/z,
                hot_only_boundary_eigenvalues_in_archived_frame=L.tolist())


def run(root):
    names=['sided-threshold','rank-threshold']
    inputs=[(root/f'fd-portal-entropy-finite-{s}-{DATE}.json').read_bytes() for s in names]
    A,B=map(json.loads,inputs)
    ids=[hashlib.sha256(x).hexdigest() for x in inputs]
    if A['input_sha256'][-1]!=ids[1] or A['window']!=B['window'] or A['table_input_sha256']!=B['table_input_sha256']:
        raise ArithmeticError('Exact same held FD background and finite threshold receipts required')
    out=[]
    for x,y in zip(A['rows'],B['rows'],strict=True):
        R,S=np.asarray(x['hot_then_cool_integrated_excess_gram'])
        H=np.asarray(y['integrated_reference_matrix'])
        if np.max(abs((R+S)/np.asarray(y['integrated_slope_matrix'])-1.))>3e-13:
            raise ArithmeticError('Both held excess matrices must recover the admitted whole excess')
        caps=[1-r['critical_other_multiplier'][-1] for r in x['fixed_hot_then_fixed_cool'][::-1]]
        out.append(certify(H,R,S,x['hot_then_cool_duration'],caps))
    e,f=[x['hot_over_cool_directional_per_clock_ratio_extrema'] for x in out]
    if np.max(abs(np.array(e)/f-1.))>3e-5:
        raise ArithmeticError('Directional spectrum must resolve on both held numerical settings')
    return dict(input_sha256=ids,window=A['window'],rows=out,
                scope='Same fixed carried tangent, two constant suppression knobs and fractional area over expansion x. Not an optimal physical EOS change, arbitrary time profile, local rate, or stability proof.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
