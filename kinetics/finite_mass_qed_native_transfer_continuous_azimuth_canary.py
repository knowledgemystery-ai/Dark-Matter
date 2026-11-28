"""Run an independent continuous alias check on two complete fixed momenta."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_continuous_azimuth import three_continuous
from finite_mass_qed_native_transfer_quadratic_azimuth_bound import tightened
from finite_mass_qed_native_transfer_three_azimuth_canary import three_node
from finite_mass_qed_timelike_pole_angular_reference import angle


def run(root,j):
    m,c,E=setup(root,j)
    p=root/f'native-fine-transfer-three-azimuth-p{j}-2026-11-28.json'
    raw=p.read_bytes()
    y=json.loads(raw)
    if y['panel']!=j or y['q']!=m['q'] or y['native_archives_sha256']!=m['archive_sha256']:
        raise ArithmeticError('Need the previously accepted untouched same fixed-q receipt')
    def calc(f):
        return angle(c,m['k'],m['omega'],m['residue'],E,'T',8,(8,6),m['q'],
                     allow_future_spacelike=True,mirror_azimuth=True,transverse_vertex_kernel=f)
    a,b=calc(three_node),calc(three_continuous)
    A,B=a[0],b[0]
    if (not np.array_equal(a[1],b[1]) or a[1].tolist()!=y['support'] or
        a[2:]!=b[2:] or a[2]!=y['angular_subpanels'] or
        np.max(abs(A/y['candidate']-1.))>3e-10 or min(B[:2])<=0):
        raise ArithmeticError('Native continuous and midpoint checks differ in geometry or gross validity')
    gross=abs(A[:2]-B[:2])/B[:2]
    net=abs(A[2]-B[2])/max(B[:2])
    if max(gross)>float(tightened(34))+3e-12:
        raise ArithmeticError('Native output breaks the proven angular alias-only envelope')
    return dict(panel=j,q=m['q'],k=m['k'],omega=m['omega'],stock_output_rule=34,
                archived_stock_34=y['stock'],replayed_three_node_midpoint_34=A.tolist(),
                independent_continuous_azimuth=B.tolist(),
                observed_forward_inverse_relative_change=gross.tolist(),
                observed_normalized_net_change=float(net),support=a[1].tolist(),
                archived_canary_sha256=sha256(raw).hexdigest(),source_sha256=sha256(Path(three_continuous.__code__.co_filename).read_bytes()).hexdigest(),
                scope='Exact-azimuth expression on one fixed-q probe only; no radial/cosine/q or total bridge result. Original jobs still unchanged.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('j',type=int,choices=(2,227))
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
