"""Timing control separates the three-node reduction from the real Pauli kernel."""
import argparse
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from early_pole_native_cold_cross_factors import transverse_real_pauli
from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_three_azimuth_canary import N,three_node
from finite_mass_qed_timelike_pole_angular_reference import angle


def run(root,j):
    a,ch,E=setup(root,j)
    variants=[(N,transverse_real_pauli),(6,three_node)]
    times=[[],[]]
    vals=[[],[]]
    for seq in ((0,1),(1,0),(0,1)):
        for i in seq:
            n,kernel=variants[i]
            t=perf_counter()
            x=angle(ch,a['k'],a['omega'],a['residue'],E,'T',8,(8,n),a['q'],
                    allow_future_spacelike=True,mirror_azimuth=True,transverse_vertex_kernel=kernel)
            times[i].append(perf_counter()-t)
            vals[i].append(x[0].tolist())
    u,v=(np.asarray(t) for t in vals)
    if np.max(abs((u-v)/u))>3e-10 or any(len(set(map(tuple,k)))!=1 for k in vals):
        raise ArithmeticError('Timed alternatives did not reproduce the same held stencil')
    return dict(panel=j,q=a['q'],pauli_standard_azimuth=N,
                candidate_heavy_azimuth=6,elapsed_seconds={'stock_pauli':times[0], 'three_node_pauli':times[1]},
                normalized_moment_max=float(np.max(abs((u-v)/u))),
                observation_only='Three interleaved consecutive observations each on this one cloud host. Timing is not predictive of total runtime.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('panel',type=int,choices=(2,227))
    a=p.parse_args()
    print(json.dumps(run(a.root,a.panel),indent=2,allow_nan=False))
