"""Downstream ratios for the frozen upper aperture; require complete D8 first."""
import argparse
import json
from pathlib import Path

import numpy as np

from early_pole_native_d8_planned_upper_real import INDICES, digest, reduce, wire
from early_pole_native_d8_upper_exact_d2d4_reference import DATE,PLAN_HASH,Q,finish


def component_boxes(datasets):
    v=np.asarray(datasets)
    if v.shape!=(3,2,3,3) or np.any(v<=0.) or not np.isfinite(v).all():
        raise ArithmeticError('Need three complete positive paired moment tables')
    a,b=v.min(axis=1),v.max(axis=1)
    return dict(old_to_new_pairs=[[2,4],[4,8]],
                observed_ladder_ratio_low_high=[
                    np.asarray([a[j]/b[i],b[j]/a[i]]).tolist() for i,j in ((0,1),(1,2))],
                independent_observed_moment_low_high=np.stack([a,b],axis=1).tolist())


def run(root,scratch):
    A=reduce(root,scratch)
    if A['panel_ids']!=list(INDICES) or any(c['plan_sha256']!=PLAN_HASH for c in A['mesh_contracts']):
        raise ArithmeticError('Require the whole frozen D8 upper aperture before comparison')
    B=root/f'early-pole-native-d8-upper-exact-d2d4-reference-{DATE}.json'
    P=root/f'd8-upper-exact-d2d4-patches-{DATE}'
    old=B.read_bytes()
    X=json.loads(old)
    if X!=finish(root,P) or X['exact_plan_sha256']!=PLAN_HASH or X['q']!=Q:
        raise ArithmeticError('Both older charts must reproduce on the exact same aperture')
    def z(mode):
        T=[[r[f'{mode}_moments'] for r in x['by_mesh']] for x in X['charts']]
        T.append(A[f'by_mesh_{mode}_totals'])
        return component_boxes(T)
    return dict(q=Q,levels=[2,4,8],moment_rows=['number','total_energy','centered_energy'],
                affine_columns=['forward','inverse','slope'],
                exact_old_reference_sha256=digest(old),d8_complete_reducer_canonical_sha256=digest(wire(A)),
                d8_observed_total_and_panel_differences=[A['raw_total_max_relative_difference'],A['raw_per_panel_max_relative_difference']],
                raw=z('raw'),native_weighted=z('weighted'),
                scope='Only the selected exact common upper aperture. No D8 full-band coverage, central weighted comparison, spatial convergence or physical occupation.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('scratch',type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.scratch),indent=2,allow_nan=False))
