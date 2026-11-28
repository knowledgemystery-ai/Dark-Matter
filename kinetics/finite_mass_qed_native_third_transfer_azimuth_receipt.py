"""Reproduce the independent three-node checks on both third-chart signs."""
import argparse
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

import numpy as np

from finite_mass_qed_native_third_transfer_azimuth_canary import TARGETS,data
from finite_mass_qed_native_transfer_quadratic_azimuth_bound import tightened


def run(archive,folder):
    anchor,_=data(archive)
    rows=[]
    for j,k in zip(TARGETS,(-1,1),strict=True):
        name=f'native-third-transfer-three-azimuth-p{j}-2026-11-28.json'
        buf=(folder/name).read_bytes()
        r=json.loads(buf)
        if (any(r[w]!=v for w,v in anchor.items()) or r['panel']!=j or r['limits']!=TARGETS[j]
            or r['q']!=sum(TARGETS[j])/2 or r['scalar_transfer_sign']!=k):
            raise ArithmeticError('This is not a declared exact third-chart canary')
        A,B=np.asarray(r['independent_reflected_stock']),np.asarray(r['three_heavy_node'])
        if (A.shape!=(3,) or B.shape!=(3,) or min(A[:2])<=0 or min(B[:2])<=0
            or not np.isfinite(np.r_[A,B]).all()):
            raise ArithmeticError('Invalid complete third sign canary')
        e=float(np.max(abs(A[:2]-B[:2])/A[:2]))
        f=float(np.max(abs(A-B))/max(A[:2]))
        if max(e,f)>3e-10 or (e,f)!=(r['max_gross_relative_difference'],r['max_normalized_difference']):
            raise ArithmeticError('Third signs must independently close under the frozen local tolerance')
        rows.append(dict(panel=j,q=r['q'],scalar_transfer_sign=k,maximum_gross_relative=e,
                         maximum_gross_normalized=f,receipt_sha256=sha256(buf).hexdigest()))
    return dict(scope='Third fixed-q azimuth controls only, not paired fine/third transfer or any third full integral.',
                derived_azimuth_only_upper_rounded_up=nextafter(float(tightened(34)),inf),
                coarse_archive_scope=[.0015,.004],complete_unpaired_coarse_rows=anchor['geometry_panels'],
                raw_archive_sha256=anchor['archive_sha256'],both_sign_canaries=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('folder',type=Path)
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
