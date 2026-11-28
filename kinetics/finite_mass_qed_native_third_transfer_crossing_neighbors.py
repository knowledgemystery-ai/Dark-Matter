"""Third-chart boundary canaries: check the signed transfer near its exact crossing."""
import argparse
from fractions import Fraction as F
import json
from math import hypot
from pathlib import Path

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_third_transfer_azimuth_canary import data
from finite_mass_qed_native_transfer_three_azimuth_canary import three_node
from finite_mass_qed_timelike_pole_angular_reference import angle

Q={222:[.002135728885107887,.0021358719432494526],
   223:[.0021358719432494526,.002135872724638262]}


def run(archive,index):
    meta,ch=data(archive)
    g=read(archive)
    p=g[index]
    w,mu,k,R=map(meta.__getitem__,('w','m','k','residue'))
    if (g[222]['limits'][1]!=g[223]['limits'][0] or p['limits']!=Q[index]
        or g[222]['limits']!=Q[222] or g[223]['limits']!=Q[223]):
        raise ArithmeticError('The same two exact crossing neighbors must be archived')
    q=sum(p['limits'])/2
    E=hypot(mu,q)
    control=F(q)**2+F(mu)**2-F(w)**2
    exact_sign=int(control>0)-int(control<0)
    sign=-1 if index==222 else 1
    if exact_sign!=sign or int(np.sign(E-w))!=sign:
        raise ArithmeticError('Independent exact binary kinematic sign check failed')
    stable=float(control)/(E+w)
    args=(ch,k,w,R,E,'T',8)
    A,S0,L0,_=angle(*args,(8,34),q,allow_future_spacelike=True,mirror_azimuth=True)
    B,S,L,_=angle(*args,(8,6),q,allow_future_spacelike=True,mirror_azimuth=True,
                    transverse_vertex_kernel=three_node)
    if np.min([A[:2],B[:2]])<=0 or S.tolist()!=S0.tolist() or L!=L0:
        raise ArithmeticError('Require identical valid supports')
    r0=float(np.max(abs(A[:2]/B[:2]-1.)))
    r1=float(np.max(abs(A-B))/max(A[:2]))
    if max(r0,r1)>3e-10:
        raise ArithmeticError('Separately tagged third fixed point needs closed drift gate')
    return dict(grid='third',panel=index,q=q,bracket=p['limits'],crossing_cut=g[222]['limits'][1],
                strict_binary_kinematic_sign=exact_sign,stable_transfer_energy=stable,
                subtraction_relative_difference=abs((E-w)/stable-1.) ,
                outer_orders=[8,8],independent_original_azimuth=34,candidate_output_azimuth=34,
                independent_gross_and_net=A.tolist(),candidate_gross_and_net=B.tolist(),
                relative_gross=r0,gross_normalized=r1,support_counts=S.tolist(),
                archive_sha256=meta['archive_sha256'],
                scope='Two boundary points only. Neither paired third integral nor physical rate is admitted.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archive',type=Path);p.add_argument('index',type=int,choices=tuple(Q))
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
