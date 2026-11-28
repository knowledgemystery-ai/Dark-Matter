"""Replay one exact D2 central panel, retaining the direct first-q moment."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import roots_legendre

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import CellChart,K,SPECS,angle,load,native,read as read_card
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_cold_mean_from_centered_energy import conditional_q

TARGET = 12
BOUNDS = [3.3059994133202632e-6,4.30263074670618e-6]
TOL = 6e-5


def basis(root, mesh):
    with TemporaryDirectory() as d:
        x = Path(d)
        l,o,p,v,h,_ = prepare(root,root/f'd2-exact-partition-patches-{DATE}',mesh)
        z,f = x/'low.jsonl',x/'final.jsonl'
        merge(o,l,p,z)
        merge(z,v,h,f)
        (old,) = [r for r in read(f) if r['panel']==TARGET]
        if old['bounds']!=BOUNDS:
            raise ArithmeticError('The exact original D2 panel changed')
        digest = hashlib.sha256(f.read_bytes()).hexdigest()
    c = native(root,2)
    m,w,R = [c[s] for s in ('scalar_mass','omega','residue')]
    if (m,w,R)!=(h['scalar_mass'],h['omega'],h['residue']):
        raise ArithmeticError('Original held pole must reproduce exactly')
    card,digest_card = read_card(root/f'early-pole-cell-endpoint-fine-d2-x05-state-{DATE}.json.gz')
    if digest_card!=c['card_hash']:
        raise ArithmeticError('Original state digest changed')
    d = CellChart(load('fine')[0],SPECS['fine'],2,card['reference_x'])
    return old,digest,c,d,card


def replay(root,mesh):
    old,digest,c,d,card = basis(root,mesh)
    m,w,R = [c[s] for s in ('scalar_mass','omega','residue')]
    f = card['endpoint_occupation'][int(address(d.ds.ed,[BOUNDS])[0])]
    n,outer,inner,az = old['mesh']
    a,b = BOUNDS
    x,v = roots_legendre(n)
    mat = np.zeros((4,3))
    for q,z in zip((a+b)/2+(b-a)*x/2,(b-a)*v/2,strict=True):
        E = np.hypot(q,m)
        F,B,S = angle(c['charges'],K,w,R,E,'T',outer,(inner,az),q,
                      occupation_callbacks=c['callbacks'])[0]
        mat += z*q*q/E*np.outer([1.,E,q*q/(E+m),q],[(1.+f)*F,f*B,F+f*S])
    err = float(np.max(abs(mat[:3]/old['coeff']-1.)))
    if not np.all(np.isfinite(mat)) or min(mat.ravel())<=0. or err>TOL:
        raise ArithmeticError('All nine original central panel terms must reclose')
    q0 = conditional_q(np.array([BOUNDS,BOUNDS]),mat[0,:2],mat[2,:2],m)
    mean = mat[3,:2]/mat[0,:2]
    if np.any(mean<q0[:,0]) or np.any(mean>q0[:,1]):
        raise ArithmeticError('Direct means outside independent moment bounds')
    return dict(mesh=old['mesh'],panel=TARGET,bounds=BOUNDS,state_sha256=c['card_hash'],
                combined_partition_sha256=digest,number_total_centered_and_q=mat.tolist(),
                max_original_relative_component_error=err,local_mean_q=mean.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('mesh',type=int,choices=(1,2))
    a=p.parse_args()
    print(json.dumps(replay(a.root,a.mesh),indent=2,allow_nan=False))
