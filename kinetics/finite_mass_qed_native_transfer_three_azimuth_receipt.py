"""Canonical equivalence receipt, keeping non-reproducible wall time out of results."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_three_azimuth_canary import TARGETS
from finite_mass_qed_native_transfer_three_azimuth_edge_probe import CUTS

TOL=3e-10


def summarize(root, folder, include_edges):
    xs=[]
    for j in TARGETS+tuple(CUTS) if include_edges else TARGETS:
        known=j in TARGETS
        name=f'native-fine-transfer-three-azimuth-p{j}-2026-11-28.json' if known else f'native-fine-transfer-three-azimuth-edge-p{j}-2026-11-28.json'
        p=folder/name
        raw=p.read_bytes()
        row=json.loads(raw)
        meta,_,_=setup(root,j if known else 2)
        q=meta['q'] if known else sum(CUTS[j])/2
        s=row['native_archives_sha256' if known else 'archive_sha256']
        if row['panel']!=j or row['q']!=q or s!=meta['archive_sha256']:
            raise ArithmeticError('The original archive, panel or q changed')
        A,B=np.asarray(row['stock']),np.asarray(row['candidate'])
        if A.shape!=(3,) or B.shape!=(3,) or min(A[:2])<0 or min(B[:2])<0 or not np.all(np.isfinite(np.r_[A,B])):
            raise ArithmeticError('Invalid independent pointwise ledgers')
        g=abs(A[:2]-B[:2])/np.maximum(A[:2],1e-65)
        d=abs(A-B)/max(max(A[:2]),1e-65)
        if max(max(g),max(d))>TOL:
            raise ArithmeticError('The three-node candidate did not meet the frozen gate')
        xs.append(dict(panel=j,q=q,stock=A.tolist(),candidate=B.tolist(),
                       gross_relative_max=float(max(g)),gross_normalized_max=float(max(d)),
                       source_receipt_sha256=hashlib.sha256(raw).hexdigest()))
    return dict(scope='Exact frozen native pointwise comparisons, same outer quadrature; no full integration claim.',
                output_azimuth_order=34,heavy_reflected_evaluations=3,comparisons=xs)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('receipt_folder',type=Path)
    p.add_argument('--with-edges',action='store_true')
    a=p.parse_args()
    print(json.dumps(summarize(a.root,a.receipt_folder,a.with_edges),indent=2,allow_nan=False))
