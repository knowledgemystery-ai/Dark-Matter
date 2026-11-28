"""Separate explicit scalar weighting from the raw held central coefficient ratio."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_bose_reweight import address,strip,reweight
from early_pole_native_cold_cross_factors import CellChart,SPECS,load,read as card
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import selected
from early_pole_native_d8_central_exact_chart_comparison import run as accepted

Q=[3e-6,5e-6]


def crossed(Y,i,j):
    a,b,c,d=Y[i,i],Y[i,j],Y[j,i],Y[j,j]
    o=(np.log(b/a)+np.log(d/c))/2.
    k=(np.log(c/a)+np.log(d/b))/2.
    u=np.log(d/a)
    if np.max(abs(o+k-u))>5e-15:
        raise ArithmeticError('Two-path weighted log decomposition does not close')
    return dict(native_ratio=(d/a).tolist(),raw_chart_change_at_fixed_scalar_donor=[(c/a).tolist(),(d/b).tolist()],
                multiplicative_occupation_factor=np.exp(o).tolist(),multiplicative_kernel_factor=np.exp(k).tolist(),
                fraction_of_native_log_change_from_explicit_occupation=(o/u).tolist())


def data(root,P,m):
    with TemporaryDirectory() as tmp:
        w=Path(tmp)
        L,O,Q0,B,H,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',m)
        A,F=w/'a',w/'b'
        merge(O,L,Q0,A);merge(A,B,H,F)
        selected(root,m,w,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
        rows=[read(f) for f in (F,w/f'full-{m}.jsonl',P)]
    r=[]; donors=[]; geometry=None
    for k,X in zip((2,4,8),rows,strict=True):
        state,_=card(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        S=CellChart(load('fine')[0],SPECS['fine'],k,state['reference_x'])
        if geometry is not None and not np.array_equal(geometry,S.ds.ed):
            raise ArithmeticError('All scalar donor grids must be exactly identical')
        geometry=S.ds.ed
        Z=[x for x in X if Q[0]<=x['bounds'][0]<x['bounds'][1]<=Q[1]]
        bounds=np.array([v['bounds'] for v in Z])
        if (len(Z)!={2:10,4:15,8:34}[k] or [bounds[0,0],bounds[-1,1]]!=Q
            or not np.array_equal(bounds[1:,0],bounds[:-1,1])):
            raise ArithmeticError('Need complete matched central aperture at each level')
        bin_ids=address(geometry,bounds)
        original=np.array([x['coeff'][0] for x in Z])
        z=np.asarray(state['endpoint_occupation'][:S.ns])
        r.append((bin_ids,strip(original,z[bin_ids])))
        donors.append(z)
    Y=np.array([[[fsum(a) for a in reweight(X,f[i]).T] for f in donors] for i,X in r])
    raw=np.array([[fsum(a) for a in X.T] for _,X in r])
    return dict(raw_number_coefficients=raw.tolist(),
                native_weighted_cross_by_raw_then_donor=Y.tolist(),
                raw_D4_over_D2=(raw[1]/raw[0]).tolist(),raw_D8_over_D4=(raw[2]/raw[1]).tolist(),
                D4_over_D2=crossed(Y,0,1),D8_over_D4=crossed(Y,1,2))


def run(root):
    r=root/f'early-pole-native-d8-central-exact-chart-comparison-{DATE}.json'
    paths=[root/f'fine-d8-central-cold-stock-mesh{m}-{DATE}.jsonl.gz' for m in (1,2)]
    p=r.read_bytes()
    R=json.loads(p)
    if json.loads(json.dumps(accepted(root,paths),allow_nan=False))!=R:
        raise ArithmeticError('Original complete stock central gate and exact chart comparison required')
    B=[data(root,f,m) for m,f in enumerate(paths,1)]
    for k in ('raw_number_coefficients','native_weighted_cross_by_raw_then_donor'):
        a,b=[np.asarray(v[k]) for v in B]
        if np.max(abs(a/b-1.))>6e-5:
            raise ArithmeticError('Both observed paired central moments must agree')
    if any(max(abs(x) for x in a['D8_over_D4']['fraction_of_native_log_change_from_explicit_occupation'])>.0051 for a in B):
        raise ArithmeticError('Expected resolved small explicit donor effect')
    return dict(q=Q,levels=([2,4,8]),columns=['forward','inverse','slope'],
                exact_central_receipt_sha256=hashlib.sha256(p).hexdigest(),by_mesh=B,
                scope='Algebraic exact-bin scalar-only cross on fixed held central kernels. Does not change masses, charged populations, phase-space evolution, or infer their causal roles. No full band or physical occupation.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
