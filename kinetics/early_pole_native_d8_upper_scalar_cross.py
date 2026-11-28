"""Third aperture donor cross using authenticated completed upper nodes only."""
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
from early_pole_native_cold_cross_factors import CellChart,SPECS,load,read as state
from early_pole_native_d8_central_weight_cross import crossed
from early_pole_native_d8_planned_upper_real import INDICES,context,panel
from early_pole_native_d8_upper_checkpoint_pack import unpack
from early_pole_native_d8_upper_exact_comparison import run as comparison
from early_pole_native_d8_upper_exact_d2d4_reference import DATE,Q,prep


def older(root,k,m,w):
    _,p,f,c=prep(root,root/f'd8-upper-exact-d2d4-patches-{DATE}',k,m)
    o=w/f'exact-joined-d{k}-{m}.jsonl'
    merge(p,f,c,o)
    return [x for x in read(o) if Q[0]<=x['bounds'][0]<x['bounds'][1]<=Q[1]]


def data(root,w,m,a):
    c=context(root,m)
    D=[dict(bounds=c[1][j:j+2],coeff=panel(root,m,w/f'mesh{m}',j,c,False)[0].tolist())
       for j in INDICES]
    groups=[older(root,k,m,w) for k in (2,4)]+[D]
    ports=[];donors=[];edges=None
    for k,rows in zip((2,4,8),groups,strict=True):
        b,d=state(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        s=CellChart(load('fine')[0],SPECS['fine'],k,b['reference_x'])
        if edges is not None and not np.array_equal(edges,s.ds.ed):
            raise ArithmeticError('Exact common scalar histogram required')
        edges=s.ds.ed
        q=np.array([x['bounds'] for x in rows])
        if (q.ndim!=2 or np.any(np.diff(q,axis=1)<=0) or list([q[0,0],q[-1,-1]])!=Q or
            not np.array_equal(q[1:,0],q[:-1,1])):
            raise ArithmeticError('Only the full selected upper aperture on each level')
        I=address(edges,q)
        f=np.array(b['endpoint_occupation'][:s.ns])
        v=np.array([x['coeff'] for x in rows])
        ports.append((I,np.stack([strip(v[:,i],f[I]) for i in range(3)],axis=1)))
        donors.append(f)
    z=np.array([[[[fsum(p) for p in reweight(v[:,j],f[I]).T] for j in range(3)]
                  for f in donors] for I,v in ports])
    raw=np.array([[[fsum(p) for p in x[:,i].T] for i in range(3)] for _,x in ports])
    for name,t in (('native_weighted',np.array([z[k,k] for k in range(3)])),('raw',raw)):
        u,v=np.moveaxis(np.asarray(a[name]['independent_observed_moment_low_high']),1,0)
        if np.any(t<u*(1-3e-13)) or np.any(t>v*(1+3e-13)):
            raise ArithmeticError('Own upper raw/weighted totals must independently match their exact acceptance')
    return dict(number_scalar_centered_cross=z.tolist(),raw_over_D4=(raw[2]/raw[1]).tolist(),
                D8_over_D4_by_moment=[crossed(z[:,:,i],1,2) for i in range(3)])


def run(root):
    p=(root/f'early-pole-native-d8-upper-exact-comparison-{DATE}.json').read_bytes()
    a=json.loads(p)
    q=[]
    with TemporaryDirectory() as t:
        w=Path(t)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',w/f'mesh{m}',m)
        if json.loads(json.dumps(comparison(root,w),allow_nan=False))!=a:
            raise ArithmeticError('Require exact previously admitted upper packages')
        q=[data(root,w,m,a) for m in (1,2)]
    x,y=[np.asarray(v['number_scalar_centered_cross']) for v in q]
    err=float(np.max(abs(x/y-1.)))
    if err>6e-5:
        raise ArithmeticError('Paired upper cross is not resolved')
    return dict(q=Q,levels=[2,4,8],moments=['number','scalar_energy','centered_energy'],
                columns=['forward','inverse','slope'],by_mesh=q,paired_cross_relative_difference=err,
                exact_upper_comparison_sha256=hashlib.sha256(p).hexdigest(),
                scope='Selected same held upper comparison with explicit scalar-only donor swap; never a physical occupation, full aperture or causal dynamics.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
