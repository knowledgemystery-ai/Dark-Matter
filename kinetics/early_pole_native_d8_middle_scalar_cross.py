"""Hold the charge kernel fixed while swapping only explicit scalar weights."""
import argparse
from hashlib import sha256
import json
from math import fsum
from pathlib import Path

import numpy as np

from early_pole_native_cold_bose_reweight import address,strip,reweight
from early_pole_native_cold_cross_factors import CellChart,DATE,SPECS,load,read as state
from early_pole_native_d8_central_weight_cross import crossed
from early_pole_native_d8_middle_first_q import Q,older_rows
from early_pole_native_d8_middle_weighted_run import context,finish,panel


def data(root,scratch,m,a):
    left=older_rows(root,m)
    c,p=context(root,m)
    ids=p['exact_clipped_panel_ids']
    xforth=[dict(bounds=c[1][j:j+2],coeff=panel(root,m,scratch/f'mesh{m}',j,c,False)[0].tolist())
             for j in ids]
    ports=[]; donors=[]; edges=None
    for k,R in zip([2,4,8],left+[xforth],strict=True):
        T,h=state(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        S=CellChart(load('fine')[0],SPECS['fine'],k,T['reference_x'])
        if edges is not None and not np.array_equal(edges,S.ds.ed):
            raise ArithmeticError('All donors require identical scalar bin edges')
        edges=S.ds.ed
        q=np.array([r['bounds'] for r in R])
        if (q.shape!=({2:10,4:24,8:52}[k],2) or [q[0,0],q[-1,-1]]!=Q or
            np.any(np.diff(q,axis=1)<=0) or not np.array_equal(q[:-1,1],q[1:,0])):
            raise ArithmeticError('Do not cross incomplete or mismatched apertures')
        f=np.asarray(T['endpoint_occupation'][:S.ns])
        ids0=address(edges,q)
        V=np.asarray([r['coeff'] for r in R])
        ports.append((ids0,np.stack([strip(V[:,i],f[ids0]) for i in range(3)],axis=1)))
        donors.append(f)
    Z=np.asarray([[[[fsum(v) for v in reweight(U[:,d],f[I]).T]
                      for d in range(3)] for f in donors] for I,U in ports])
    raw=np.asarray([[[fsum(t) for t in v[:,d].T] for d in range(3)] for _,v in ports])
    if np.max(abs(Z[2,2]/a['weighted_moments_both_D8_meshes'][m-1]-1.))>5e-13:
        raise ArithmeticError('Own middle scalar weights must reproduce all original D8 totals')
    return dict(weighted_cross_by_raw_then_scalar_donor=Z.tolist(),
                all_raw_coefficients_by_level=raw.tolist(),
                raw_D8_over_D4=(raw[2]/raw[1]).tolist(),
                D4_over_D2_by_moment=[crossed(Z[:,:,i],0,1) for i in range(3)],
                D8_over_D4_by_moment=[crossed(Z[:,:,i],1,2) for i in range(3)])


def run(root,scratch,receipt):
    r=receipt.read_bytes()
    a=json.loads(r)
    if json.loads(json.dumps(finish(root,scratch),allow_nan=False))!=a:
        raise ArithmeticError('Original pair must pass before applying scalar donor cross')
    result=[data(root,scratch,m,a) for m in (1,2)]
    def drift(k):
        u,v=[np.asarray(r[k]) for r in result]
        return float(np.max(abs(u/v-1.)))
    spread=max(drift(k) for k in ('weighted_cross_by_raw_then_scalar_donor','all_raw_coefficients_by_level'))
    if spread>6e-5:
        raise ArithmeticError('Independent original meshes do not agree under scalar-only cross')
    old=(root/f'early-pole-native-d8-central-weight-cross-{DATE}.json').read_bytes()
    ref=sha256(old).hexdigest()
    if ref!='dcf71fe52319fefad6cfed2c6aedeb9bb670e86b3559d04d236d155c549713f9':
        raise ArithmeticError('Require the previously closed central comparison for the cross-band contrast')
    central=json.loads(old)
    C=[v['D8_over_D4']['multiplicative_occupation_factor'][:2] for v in central['by_mesh']]
    G=[v['D8_over_D4_by_moment'][0]['multiplicative_occupation_factor'][:2] for v in result]
    sign=lambda x:[int(y>1)-int(y<1) for y in x]
    factor=dict(central_receipt_sha256=ref,central_q=central['q'],middle_q=Q,
                central_factors_forward_inverse=C,middle_factors_forward_inverse=G,
                signs_from_unity_central=[sign(v) for v in C],signs_from_unity_middle=[sign(v) for v in G])
    return dict(q=Q,levels=[2,4,8],moments=['number','scalar_energy','centered_energy'],
                number_scalar_factor_cross_band_contrast=factor,
                columns=['forward','inverse','slope'],by_mesh=result,maximum_observed_paired_relative_spread=spread,
                exact_middle_receipt_sha256=sha256(r).hexdigest(),
                scope='Only explicit scalar coefficients crossed in identical bins; not a causal split of charge dynamics, actual populations, or full rates.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','scratch','receipt'):p.add_argument(k,type=Path)
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
