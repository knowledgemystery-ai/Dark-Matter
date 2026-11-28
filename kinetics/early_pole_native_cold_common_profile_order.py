"""Sharp D2/D4 ordering for any common nonnegative piecewise band occupation."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_bose_reweight import address,strip
from early_pole_native_cold_cross_factors import CellChart,SPECS,load,read as read_state
from early_pole_native_cold_exact_paired_bands import run as accepted
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import selected,totals


def shared_edges(rows):
    return sorted(set.intersection(*[{x for v in r for x in v['bounds']} for r in rows]))


def measures(root,rows,k,e,raw):
    q=np.array([p['bounds'] for p in rows])
    v=np.array([p['coeff'] for p in rows])
    if raw:
        s,_=read_state(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        d=CellChart(load('fine')[0],SPECS['fine'],k,s['reference_x'])
        f=np.asarray(s['endpoint_occupation'][:d.ns])[address(d.ds.ed,q)]
        v=np.stack([strip(v[:,i],f) for i in range(3)],axis=1)
    m=[(q[:,0]>=a)&(q[:,1]<=b) for a,b in zip(e[:-1],e[1:],strict=True)]
    if not np.all(np.sum(m,axis=0)==1) or any(not np.any(x) for x in m):
        raise ArithmeticError('Every exact retained panel must appear in a single shared interval')
    x=np.array([totals(v[p]) for p in m])
    if np.max(abs((rows[0]['scalar_mass']*x[:,0]+x[:,2])/x[:,1]-1.))>2e-13:
        raise ArithmeticError('Paired total/centered identity must close')
    inverse=[fsum(x[:,j,1]) for j in range(3)]
    return x[:,:,2]/inverse


def audit(tensor):
    A=np.asarray(tensor)
    if A.ndim!=4 or A.shape[:2]!=(2,2) or A.shape[-1]!=3 or np.min(A)<=0. or not np.isfinite(A).all():
        raise ArithmeticError('Two complete exact chart/mesh sets of positive slopes required')
    a,b=A.min(axis=0),A.max(axis=0)
    L,U=a[0]/b[1],b[0]/a[1]
    if np.any(L[:-1]<=U[1:]):
        raise ArithmeticError('Strict ordered average ratio must resolve at each shared face')
    return dict(D2_to_D4_slope_ratio_low_high=[L.tolist(),U.tolist()],
                sharp_within_each_mesh_maxima=np.max(A[:,0]/A[:,1],axis=1).tolist(),
                two_mesh_uniform_ratio_upper=np.max(U,axis=0).tolist())


def run(root):
    p=root/f'early-pole-native-cold-exact-paired-bands-{DATE}.json'
    raw=p.read_bytes()
    C=json.loads(raw)
    if accepted(root)!=C:
        raise ArithmeticError('Replay both whole exact paired partitions')
    out=[[],[]]; edges=None
    for m in (1,2):
        with TemporaryDirectory() as t:
            w=Path(t)
            L,O,Q,B,H,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',m)
            G,F=w/'2-start',w/'2-finish'
            merge(O,L,Q,G)
            merge(G,B,H,F)
            selected(root,m,w,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
            rows=[read(f) for f in (F,w/f'full-{m}.jsonl')]
        e=shared_edges(rows)
        if len(e)!=14 or (edges is not None and edges!=e) or [e[0],e[-1]]!=[C['rows'][0]['q'][0],C['rows'][-1]['q'][1]]:
            raise ArithmeticError('Common exact aperture topology changed')
        edges=e
        for i in (0,1):
            out[i].append([measures(root,z,k,e,bool(i)) for z,k in zip(rows,(2,4),strict=True)])
    weighted,raw_test=map(audit,out)
    k=np.asarray(weighted['two_mesh_uniform_ratio_upper'])
    if np.max(k)>=1.:
        raise ArithmeticError('Whole sign implication is not resolved on the shared intervals')
    W=np.asarray(out[1])
    # Deliberately counterfactual raw algebra: turn on one common lowest
    # interval only, calibrating on the fine D4 number response.
    n=0.9/W[1,1,0,0]
    example=(n*W[:,:,0,0]-1.).tolist()
    if any(not x>0.>y for x,y in example):
        raise ArithmeticError('Raw counterfactual should display the opposite sign possibility')
    return dict(shared_edges=edges,rows=['number','total_energy','centered_energy'],weighted=weighted,
                weighted_D2_net_over_inverse_if_D4_nonpositive_upper=(k-1.).tolist(),
                weighted_D4_net_over_inverse_if_D2_nonnegative_lower=(1./k-1.).tolist(),
                raw_kernel_counterfactual=raw_test,
                raw_lowest_interval_only_test_occupation=float(n),raw_lowest_interval_example_number_net_D2_D4=example,
                paired_receipt_sha256=hashlib.sha256(raw).hexdigest(),
                scope='Common nonnegative test profile constant on each of the 13 exact shared intervals; held scalar weights retained for the sign theorem. Raw example is algebraic only. No arbitrary subinterval shape, physical occupation, D8 rate, or spatial convergence.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
