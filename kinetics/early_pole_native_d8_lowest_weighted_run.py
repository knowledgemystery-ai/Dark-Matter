"""Compute only the frozen lower D8 aperture after its exact arithmetic canary."""
import argparse
import fcntl
from fractions import Fraction as F
from hashlib import sha256
import json
from math import fsum,inf,nextafter
from pathlib import Path

import numpy as np

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_native_cold_bose_reweight import address,strip
from early_pole_native_cold_cross_factors import DATE,CellChart,SPECS,angle,load,native,read,transverse_real_pauli
from early_pole_native_d8_lowest_coarse_canary import PLAN,JOIN,run as canary_replay
from early_pole_native_d8_lowest_geometry_plan import run as geometry
from early_pole_native_d8_planned_upper_real import panel
from finite_mass_qed_timelike_pole_angular_reference import radial

CANARY='4fa7aae634cb8b58c87b0717c662c8957c81c91fcc5debc5fccd572d0143709d'
GATE=6e-5


def h(b):
    return sha256(b).hexdigest()


def bind(root,plan,prior,canary_dir,canary_receipt):
    b=plan.read_bytes()
    r=canary_receipt.read_bytes()
    p,t=map(json.loads,(b,r))
    if (h(b)!=PLAN or h(prior.read_bytes())!=JOIN or h(r)!=CANARY or p!=geometry(root)
            or t['paired_stock_real_relative_difference']>2e-12):
        raise ArithmeticError('Both exact same-pole lower controls and earlier contiguous receipts are required')
    if any(h((canary_dir/name).read_bytes())!=v for name,v in t['matching_real_sha256'].items()) or h(
            (canary_dir/'stock-linear.jsonl').read_bytes())!=t['static_original_stock_sha256']:
        raise ArithmeticError('Canary fixture must be the exact full original source')
    return p,t


def context(root,plan,m):
    c,s=read(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    spl=plan['native_q3_cut_children']
    o=stock(c,m,None,topology_only=True,splits=spl,patch_only=bool(spl))
    e=o['edges']
    I=plan['panel_ids']
    a=h(json.dumps(e,separators=(',',':')).encode())
    if a!=plan['updated_topology_sha256'] or s!=plan['frozen_state_sha256'] or [e[I[0]],e[I[-1]+1]]!=plan['q']:
        raise ArithmeticError('Original state, cut and complete prospective topology required')
    d=CellChart(load('fine')[0],SPECS['fine'],8,c['reference_x'])
    f=np.asarray(c['endpoint_occupation'][:d.ns])
    n=native(root,8)
    if n['card_hash']!=s or any(n[k]!=o[k] for k in ('scalar_mass','omega','residue')):
        raise ArithmeticError('Same independently reconstructed stock and real Pauli pole required')
    references=[Path(__file__),*[Path(f.__code__.co_filename) for f in (stock,geometry,native,radial,angle,transverse_real_pauli,panel)]]
    meta=dict(**{k:v for k,v in o.items() if k not in ('edges','recalculated_panel_indices')},
              exact_scope='D8-lowest-weighted-only',plan_sha256=PLAN,canary_sha256=CANARY,
              preceding_contiguous_scope_sha256=JOIN,original_state_sha256=s,topology_sha256=a,
              source_sha256_by_module={p.name:h(p.read_bytes()) for p in references})
    return meta,e,d.ds.ed,f,n


def work(root,scratch,plan,t,canary_dir,m):
    C=context(root,plan,m)
    q=scratch/f'mesh{m}'
    q.mkdir(parents=True,exist_ok=True)
    I=plan['panel_ids']
    with (q/'worker.lock').open('a+b') as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        j0=plan['coarse_canary_patch_id']
        if m==1:
            cache=[json.loads((canary_dir/x).read_bytes())['record'] for x in sorted(t['matching_real_sha256'])]
            if len(cache)!=4 or any(z['contract']['bounds']!=C[1][j0:j0+2] or
                    z['contract']['mesh']!=C[0]['mesh'] for z in cache):
                raise ArithmeticError('Only identical original coarse Gauss data may seed')
            z,_=panel(root,1,q,j0,C,False,[v['angle'] for v in cache])
            if np.max(abs(z/np.asarray(t['by_coefficient_original_stock'])-1.))>2e-12:
                raise ArithmeticError('Seed did not reconstruct stock coefficients')
        mid=len(I)//2
        for i in [j for pair in zip(I[:mid],I[mid:][::-1],strict=True) for j in pair]:
            if m!=1 or i!=j0:
                panel(root,m,q,i,C,True)
            print(json.dumps(dict(mesh=m,panel=i)),flush=True)


def finish(root,scratch,p):
    V=[];W=[];X=[]
    for m in (1,2):
        C=context(root,p,m)
        q=scratch/f'mesh{m}'
        exp=[f'upper-{j:03d}-{i:02d}.json' for j in p['panel_ids'] for i in range(C[0]['mesh'][0])]
        f=sorted(q.glob('upper-*.json'))
        if [v.name for v in f]!=exp:
            raise ArithmeticError('Both complete exact originally planned lower meshes required')
        rows=[panel(root,m,q,j,C,False) for j in p['panel_ids']]
        a=np.asarray([x[0] for x in rows]);o=np.asarray([x[1] for x in rows])
        b=np.stack([strip(a[:,j],o) for j in range(3)],axis=1)
        for z in (a,b):
            if (np.min(z)<=0 or not np.isfinite(z).all() or
                    np.max(abs((C[0]['scalar_mass']*z[:,0]+z[:,2])/z[:,1]-1.))>3e-13 or
                    np.max(abs((z[:,:,1]+z[:,:,2])/z[:,:,0]-1.))>6e-13):
                raise ArithmeticError('Positive independently centered-energy and affine closure failed')
        W.append(a);V.append(b);X.append({u.name:h(u.read_bytes()) for u in f})
    collapse=lambda x: [[fsum(x[:,i,j]) for j in range(3)] for i in range(3)]
    d=[max(float(np.max(abs(a/b-1.))),float(np.max(abs(np.asarray(collapse(a))/collapse(b)-1.)))) for a,b in (W,V)]
    if max(d)>GATE:
        raise ArithmeticError(('Original 6e-5 held lower weighted and raw gate did not pass',d))
    low,high=np.minimum(*W),np.maximum(*W)
    n=F(p['held_n'])
    zz=[]
    for i in range(3):
        a=sum(n*F(t)-F(u) for t,u in zip(low[:,i,2],high[:,i,1],strict=True))
        b=sum(n*F(t)-F(u) for t,u in zip(high[:,i,2],low[:,i,1],strict=True))
        zz.append(dict(exact=[str(a),str(b)],enclosure=[nextafter(float(a),-inf),nextafter(float(b),inf)],
                       sign=int(a>0)-int(b<0)))
    return dict(scope='Only this exact [1,3] native D8 fixed-pole interval. No earlier/larger sum or physical inference.',
                q=p['q'],held_n=p['held_n'],exact_ids=p['panel_ids'],node_hashes=X,
                weighted_and_raw_max_drift=d,strict_gate=GATE,
                weighted_totals=[collapse(u) for u in W],raw_totals=[collapse(u) for u in V],net_weighted=zz)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','plan','prior','canary_dir','canary_receipt','scratch'):
        p.add_argument(name,type=Path)
    p.add_argument('mode',choices=('admit','mesh1','mesh2','finish'))
    a=p.parse_args();plan,t=bind(a.root,a.plan,a.prior,a.canary_dir,a.canary_receipt)
    if a.mode=='admit':
        if canary_replay(a.root,a.plan,a.prior,a.canary_dir,False)!=t:
            raise ArithmeticError('Lower original canary must replay exactly before either worker starts')
        print(json.dumps(dict(accepted=True,plan_sha256=PLAN,canary_sha256=CANARY,
                              source_sha256=h(Path(__file__).read_bytes())),indent=2))
    elif a.mode=='finish':
        print(json.dumps(finish(a.root,a.scratch,plan),indent=2,allow_nan=False))
    else:
        work(a.root,a.scratch,plan,t,a.canary_dir,int(a.mode[-1]))
