"""Measure only the frozen D8 8-to-10 aperture with the accepted exact method."""
import argparse
import fcntl
import json
from math import fsum
from pathlib import Path
from shutil import copytree
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_native_cold_cross_factors import DATE, K, CellChart, SPECS, angle, load, native, read, transverse_real_pauli
from early_pole_native_d4_exact_partition import selected,totals
from early_pole_native_d8_8to10_coarse_canary import run as canary
from early_pole_native_d8_8to10_plan import run as geometry
from early_pole_native_d8_planned_upper_real import panel,digest
from finite_mass_qed_timelike_pole_angular_reference import radial


def context(root,m):
    raw=(root/f'early-pole-native-d8-8to10-plan-{DATE}.json').read_bytes()
    P=json.loads(raw)
    if P!=geometry(root):
        raise ArithmeticError('Exact frozen 8-to-10 aperture required')
    a,h=read(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    T=stock(a,m,None,topology_only=True,splits=P['additional_exact_cuts'],patch_only=True)
    edges=T['edges']
    hh=digest(json.dumps(edges,separators=(',',':')).encode())
    if h!=P['state_sha256'] or hh!=P['split_topology_sha256']:
        raise ArithmeticError('Expected exact split topology')
    c=native(root,8)
    if (c['card_hash']!=h or any(c[k]!=T[k] for k in ('scalar_mass','omega','residue'))):
        raise ArithmeticError('Native pole must agree with stock')
    d=CellChart(load('fine')[0],SPECS['fine'],8,a['reference_x'])
    f=np.asarray(a['endpoint_occupation'][:d.ns])
    src=[Path(__file__),*[Path(x.__code__.co_filename) for x in (stock,native,angle,radial,panel,transverse_real_pauli)]]
    meta=dict(**{k:v for k,v in T.items() if k not in ('edges','recalculated_panel_indices')},
              exact_scope='D8-8to10-weighted-only',plan_sha256=digest(raw),state_sha256=h,topology_sha256=hh,
              mirror_azimuth=True,source_sha256_by_module={p.name:digest(p.read_bytes()) for p in src})
    return (meta,edges,d.ds.ed,f,c),P


def work(root,w,m,seed_only=False):
    w.mkdir(parents=True,exist_ok=True)
    C,P=context(root,m)
    with (w/'worker.lock').open('a+b') as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        accepted=json.loads((root/f'early-pole-native-d8-8to10-coarse-canary-{DATE}.json').read_bytes())
        ref=root/f'd8-8to10-coarse-canary-checkpoints-{DATE}'
        with TemporaryDirectory() as d:
            t=Path(d)/'canary'
            copytree(ref,t)
            if len(list(t.glob('gap-real-*.json')))!=4 or len((t/'stock-linear.jsonl').read_bytes().splitlines())!=1:
                raise ArithmeticError('All previous 8-to-10 arithmetic canary records are required')
            if canary(root,t)!=accepted:
                raise ArithmeticError('Stock-vs-real 8-to-10 canary must replay exactly')
        j=C[1].index(P['coarse_canary_original_bounds'][0])
        if C[1][j:j+2]!=P['coarse_canary_original_bounds'] or j not in P['exact_clipped_panel_ids']:
            raise ArithmeticError('Canary can seed only its identical 8-to-10 interior panel')
        if m==1:
            src=[json.loads((ref/f'gap-real-{i}.json').read_bytes())['angle'] for i in range(4)]
            x,_=panel(root,m,w,j,C,False,src)
            if np.max(abs(x/np.asarray(accepted['stock']['coeff'])-1.))>2e-12:
                raise ArithmeticError('Exact canary node conversion disagrees with stock')
            print(json.dumps(dict(seed=j,mesh=m,contract=C[0])),flush=True)
        if not seed_only:
            ids=P['exact_clipped_panel_ids']
            mid=len(ids)//2
            order=[x for ab in zip(ids[:mid],ids[mid:][::-1],strict=True) for x in ab]
            for i in order:
                if m!=1 or i!=j:
                    panel(root,m,w,i,C,True)
                print(json.dumps(dict(complete_panel=i,mesh=m)),flush=True)


def finish(root,w):
    all_=[]; hashes=[]
    for m in (1,2):
        C,P=context(root,m)
        path=w/f'mesh{m}'
        ids=P['exact_clipped_panel_ids']
        if len(list(path.glob('upper-*.json')))!=len(ids)*C[0]['mesh'][0]:
            raise ArithmeticError('Need both complete pairs of exact 8-to-10 records')
        a=np.array([panel(root,m,path,j,C,False)[0] for j in ids])
        if (np.any(a<=0.) or np.max(abs((C[0]['scalar_mass']*a[:,0]+a[:,2])/a[:,1]-1.))>3e-13
                or np.max(abs((a[:,:,1]+a[:,:,2])/a[:,:,0]-1.))>6e-13):
            raise ArithmeticError('Exact held energy and affine ledger identities must close')
        all_.append(a)
        hashes.append({p.name:digest(p.read_bytes()) for p in sorted(path.glob('upper-*.json'))})
    A,B=all_
    err=float(np.max(abs(A/B-1.)))
    if err>6e-5:
        raise ArithmeticError('The exact 8-to-10 comparison is underresolved on the paired observed meshes')
    L,H=np.minimum(A,B),np.maximum(A,B)
    n=P['held_occupation']
    box=[fsum(n*L[:,0,2]-H[:,0,1]),fsum(n*H[:,0,2]-L[:,0,1])]
    with TemporaryDirectory() as t:
        M=np.array([totals(selected(root,m,Path(t),n,root/f'cold-lowest-exact-aperture-patches-{DATE}')[0][3])
                    for m in (1,2)])
    R=np.array([totals(L),totals(H)])
    return dict(q=P['q'],n=n,exact_retained_ids=P['exact_clipped_panel_ids'],
                held_net_8to10_D8=box,observed_D8_sign=int(box[0]>0)-int(box[1]<0),
                known_D4_number_net_box=P['older_held_number_boxes'][1],
                weighted_moments_both_D8_meshes=[totals(x).tolist() for x in (A,B)],
                weighted_D8_over_D4_low_high=[(R[0]/M.max(axis=0)).tolist(),(R[1]/M.min(axis=0)).tolist()],
                maximum_D8_observed_paired_component_spread=err,
                node_file_sha256=hashes,
                scope='Exact weighted held 8-to-10 only. Not central or raw upper coverage, true continuum-error or physical-occupation inference.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('scratch',type=Path)
    p.add_argument('mode',choices=('seed1','seed2','mesh1','mesh2','finish'))
    a=p.parse_args()
    if a.mode=='finish':
        print(json.dumps(finish(a.root,a.scratch),indent=2,allow_nan=False))
    else:
        m=int(a.mode[-1]);work(a.root,a.scratch/f'mesh{m}',m,a.mode.startswith('seed'))
