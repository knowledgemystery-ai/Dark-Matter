"""Admit only the complete local axis diagnostic, never the whole bridge."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from finite_mass_qed_native_transfer_axis_probe import PLAN,EXPECTED,analyze,setup


def run(root, received):
    groups=[]
    hashes={}
    counterfactual=[]
    for p in EXPECTED:
        meta,_,_=setup(root,p)
        group=[]
        for i in range(len(PLAN)):
            name=f'axis-probe-{p}-{i}.json'
            b=(received/name).read_bytes()
            r=json.loads(b)
            if any(r[k]!=v for k,v in meta.items()):
                raise ArithmeticError('Probe source metadata drifted')
            C=r['coefficients']
            if (len(C)!=3 or not np.all(np.isfinite(C)) or min(C[:2])<=0 or
                abs(C[0]-C[1]-C[2])/max(C[:2])>5e-13):
                raise ArithmeticError('Both gross channels and net closure required')
            hashes[name]=hashlib.sha256(b).hexdigest()
            group.append(r)
        groups.append(group)
        name=f'coarse-azimuth-{p}.json'
        b=(received/name).read_bytes()
        t=json.loads(b)
        if (any(t[k]!=v for k,v in meta.items()) or t['orders']!=[8,8,12]
            or t['config']!='coarse_azimuth_with_medium_rest' or t['mirror'] is not True
            or t['support_counts']!=group[2]['support_counts']):
            raise ArithmeticError('Isolated coarse azimuth metadata or support mismatch')
        u=np.asarray(t['coefficients'])
        v=np.asarray(group[2]['coefficients'])
        w=np.asarray(group[0]['coefficients'])
        if (u.shape!=(3,) or not np.all(np.isfinite(u)) or min(u[:2])<=0
            or abs(u[0]-u[1]-u[2])/max(u[:2])>5e-13):
            raise ArithmeticError('Invalid isolated coarse azimuth coefficients')
        den=np.r_[v[:2],max(v[:2])]
        counterfactual.append(dict(panel=p,all_coarse_minus_medium=((w-v)/den).tolist(),
                                  azimuth_coarse_minus_medium_with_other_axes_fixed=((u-v)/den).tolist(),
                                  residual_other_axis_change_at_coarse_azimuth=((w-u)/den).tolist()))
        hashes[name]=hashlib.sha256(b).hexdigest()
    return dict(kind='fixed-q local quadrature axis diagnostic',results=analyze(groups),
                coarse_azimuth_counterfactual=counterfactual,receipt_hashes=hashes,
                scope='Two complete point checks only. Cannot certify any integrated rate, identify the global failure cause, or replace a complete independent q refinement.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root', type=Path)
    p.add_argument('received', type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.received),indent=2,allow_nan=False))
