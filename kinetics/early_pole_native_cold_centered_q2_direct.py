"""Measure the center-times-q² slope in the three bins not fully certified."""
import argparse
import hashlib
import json
import os
from math import fsum
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_endpoint_continuum_cold_band_receipt import read,reduce
from early_pole_endpoint_fine_d4_cold_continuum_ladder import DATE,unpacked_hash
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import K,CellChart,SPECS,angle,load,native,read as read_state
from early_pole_native_cold_common_q2_ramp import run as archived

LIMIT=2.287359695506477e-6
TOL=6e-5


def context(root,k,m):
    L=json.loads((root/f'early-pole-fine-d4-cold-continuum-ladder-{DATE}.json').read_bytes())
    i={2:1,4:2}[k]
    src=root/f'fine-d{k}-endpoint-continuum-cold-{m}.jsonl.gz'
    p=root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz'
    S,h=read_state(p)
    hx=unpacked_hash(src)
    if hx!=L['raw_uncompressed_sha256'][i][m-1] or h!=L['cards'][i]['state_sha256_uncompressed']:
        raise ArithmeticError('Exact native stock source bytes required')
    A,X,M=reduce(src)
    T=stock(S,m,None,topology_only=True)
    if T['edges']!=[X[0][0],*[b for _,b in X]] or any(T[j]!=v for j,v in M.items()):
        raise ArithmeticError('Original quadrature must replay')
    rows=[z for z in read(src) if z['bounds'][1]<=LIMIT]
    if len(rows)!={2:6,4:12}[k] or rows[0]['bounds'][0]!=1e-6 or rows[-1]['bounds'][1]!=LIMIT:
        raise ArithmeticError('Exactly three frozen positive profiles and their native hosts required')
    d=CellChart(load('fine')[0],SPECS['fine'],k,S['reference_x'])
    f=np.asarray(S['endpoint_occupation'][:d.ns])[address(d.ds.ed,[z['bounds'] for z in rows])]
    return rows,M,f,A[2,1],dict(state_sha256=h,source_sha256=hx,level=k,mesh=M['mesh'],
                            runner_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


def validated(body,z,signature):
    if body['contract']!=dict(**signature,panel=z['panel'],bounds=z['bounds']):
        raise ArithmeticError('Changed native panel checkpoint provenance')
    A=np.asarray(body['number_total_centered_centered_q2'])
    err=float(np.max(abs(A[:3]/np.asarray(z['coeff'])-1.)))
    if A.shape!=(4,3) or np.min(A)<=0. or err>TOL or abs(err-body['replayed_old_components_max_relative'])>1e-15:
        raise ArithmeticError('First nine terms must close')
    l,h=z['bounds']
    if np.any(A[3]/A[2]<l*l) or np.any(A[3]/A[2]>h*h):
        raise ArithmeticError('New moment must stay on its exact support')
    return A


def work(root,w,k,m):
    rows,T,f,_,sig=context(root,k,m)
    c=native(root,k)
    mass,omega,res=[c[j] for j in ('scalar_mass','omega','residue')]
    if (mass,omega,res)!=(T['scalar_mass'],T['omega'],T['residue']):
        raise ArithmeticError('Independent held pole must match stock')
    n,a,b,v=T['mesh']; x,W=roots_legendre(n)
    p=w/f'd{k}-m{m}.jsonl'
    done=read(p) if p.exists() else []
    if len(done)>len(rows):
        raise ArithmeticError('No extra results in a frozen worker')
    for t,z in zip(done,rows):
        validated(t,z,sig)
    with p.open('a',encoding='utf-8',buffering=1) as out:
        for i,z in enumerate(rows[len(done):],len(done)):
            l,h=z['bounds']
            mat=np.zeros((4,3))
            for q,t in zip((l+h)/2+(h-l)*x/2,(h-l)*W/2,strict=True):
                e=np.hypot(q,mass)
                u=q*q/(e+mass)
                F,B,D=angle(c['charges'],K,omega,res,e,'T',a,(b,v),q,occupation_callbacks=c['callbacks'])[0]
                mat+=t*q*q/e*np.outer([1.,e,u,u*q*q],[(1.+f[i])*F,f[i]*B,F+f[i]*D])
            delta=float(np.max(abs(mat[:3]/np.asarray(z['coeff'])-1.)))
            rec=dict(contract=dict(**sig,panel=z['panel'],bounds=z['bounds']),number_total_centered_centered_q2=mat.tolist(),
                     replayed_old_components_max_relative=delta)
            validated(rec,z,sig)
            print(json.dumps(rec,allow_nan=False),file=out,flush=True)
            os.fsync(out.fileno())


def finish(root,w):
    p=root/f'early-pole-native-cold-common-q2-ramp-{DATE}.json'
    raw=p.read_bytes()
    J=json.loads(raw)
    if archived(root)!=J:
        raise ArithmeticError('Require exact previous common-ramp moment baseline')
    all_=[]; hashes=[]
    for k in (2,4):
        both=[]; h=[]
        for m in (1,2):
            stock_rows,_,_,norm,sig=context(root,k,m)
            r=w/f'd{k}-m{m}.jsonl'
            rows=read(r)
            if len(rows)!=len(stock_rows):
                raise ArithmeticError('Both complete exact meshes are required')
            v=[validated(x,z,sig) for x,z in zip(rows,stock_rows,strict=True)]
            edges=J['edges'][:4]
            result=[]
            for a,b in zip(edges[:-1],edges[1:],strict=True):
                use=[M for M,x in zip(v,stock_rows,strict=True) if a<=x['bounds'][0]<x['bounds'][1]<=b]
                z,t=[fsum(M[i,2] for M in use) for i in (2,3)]
                p=(t-a*a*z)/((b-a)*(b+a))
                result.append([p/norm,(z-p)/norm])
            both.append(result);h.append(unpacked_hash(r))
        arr=np.array(both)
        if np.any(arr<=0.) or np.max(abs(arr[0]/arr[1]-1.))>TOL:
            raise ArithmeticError('New centered-ramp integrals must resolve on both numerical meshes')
        all_.append(arr);hashes.append(h)
    a,b=all_
    ratio=[a.min(axis=0)/b.max(axis=0),a.max(axis=0)/b.min(axis=0)]
    rest=np.asarray(J['ratio_upper_rising_then_falling_by_bin'])[3:,:,2]
    rr=np.concatenate((ratio[1],rest))
    return dict(q_edges_first_three=J['edges'][:4],rising_then_falling_normalized_gains_D2_D4=[x.tolist() for x in all_],
                first_three_ratio_D2_over_D4_low_high=[x.tolist() for x in ratio],
                maximum_centered_ratio_from_direct_and_bounded=np.max(rr).item(),
                centered_all_affine_cases_ordered_on_this_test=bool(np.max(rr)<1.),
                prior_ramp_receipt_sha256=hashlib.sha256(raw).hexdigest(),replayed_ledgers_sha256=hashes,
                scope='Original held stock nodes on three shared intervals; no inferred continuum error, live occupation, actual collision history or unfinished D8 data.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('scratch',type=Path)
    p.add_argument('mode',choices=('plan','d2m1','d2m2','d4m1','d4m2','finish'))
    a=p.parse_args();a.scratch.mkdir(parents=True,exist_ok=True)
    if a.mode=='finish':
        print(json.dumps(finish(a.root,a.scratch),indent=2,allow_nan=False))
    elif a.mode=='plan':
        for k in (2,4):
            for m in (1,2):
                rows,*_=context(a.root,k,m)
                print(k,m,[z['panel'] for z in rows])
    else:
        work(a.root,a.scratch,int(a.mode[1]),int(a.mode[3]))
