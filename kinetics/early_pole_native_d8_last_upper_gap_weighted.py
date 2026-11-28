"""Complete both exact final-gap ledgers only after the guarded canary replays."""
import argparse
import fcntl
import json
from fractions import Fraction as F
from math import inf,nextafter
from pathlib import Path

import numpy as np

from early_pole_native_cold_bose_reweight import strip
from early_pole_native_d4_exact_partition import totals
from early_pole_native_d8_last_upper_gap_canary import canary, context
from early_pole_native_d8_planned_upper_real import digest, panel

TOL=6e-5


def verify(root,prior,prior_receipt,canary_dir,canary_receipt):
    b=canary_receipt.read_bytes()
    r=json.loads(b)
    if canary(root,canary_dir,prior,prior_receipt,False)!=r:
        raise ArithmeticError('Require byte-bound original prior acceptance and exact independent canary replay')
    return r,digest(b)


def weight_context(root,m,prior_hash,canary_sha):
    a,stock,C,ids=context(root,m,prior_hash)
    C[0]['canary_receipt_sha256']=canary_sha
    C[0]['full_worker_source_sha256']=digest(Path(__file__).read_bytes())
    return C,ids


def work(root,scratch,prior,prior_receipt,canary_dir,canary_receipt,m):
    r,h=verify(root,prior,prior_receipt,canary_dir,canary_receipt)
    C,ids=weight_context(root,m,r['contract']['accepted_preceding_8to10_sha256'],h)
    s=scratch/f'mesh{m}'
    s.mkdir(exist_ok=True,parents=True)
    with (s/'worker.lock').open('a+b') as lock:
        fcntl.flock(lock.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        j0=r['panel'] if m==1 else None
        if j0 is not None:
            a=[]
            for name,hash_ in sorted(r['real_node_sha256'].items()):
                b=(canary_dir/name).read_bytes()
                if digest(b)!=hash_:
                    raise ArithmeticError('Changed canary node bytes')
                a.append(json.loads(b)['record']['angle'])
            if len(a)!=C[0]['mesh'][0]:
                raise ArithmeticError('Complete exact coarse canary required')
            z,_=panel(root,m,s,j0,C,False,a)
            if np.max(abs(z/np.asarray(r['independent_stock_coefficients'])-1.))>2e-12:
                raise ArithmeticError('The seed did not reclose against the independent coarse stock')
        mid=len(ids)//2
        order=[j for duo in zip(ids[:mid],ids[mid:][::-1],strict=True) for j in duo]
        for j in order:
            if j!=j0:
                panel(root,m,s,j,C,True)
            print(json.dumps(dict(mesh=m,panel=j)),flush=True)


def gate(A,B,mass):
    for X in (A,B):
        if (X.ndim!=3 or X.shape[1:]!=(3,3) or np.min(X)<=0 or not np.isfinite(X).all() or
                np.max(abs((mass*X[:,0]+X[:,2])/X[:,1]-1.))>3e-13 or
                np.max(abs((X[:,:,1]+X[:,:,2])/X[:,:,0]-1.))>6e-13):
            raise ArithmeticError('Positive affine and independent centered energy must close')
    if A.shape!=B.shape:
        raise ArithmeticError('Both exact meshes must cover all panels')
    diff=max(float(np.max(abs(A/B-1.))),float(np.max(abs(totals(A)/totals(B)-1.))))
    if diff>TOL:
        raise ArithmeticError(('Underresolved final gap under unchanged panel and total threshold',diff))
    return diff


def finish(root,scratch,prior,prior_receipt,canary_dir,canary_receipt):
    r,h=verify(root,prior,prior_receipt,canary_dir,canary_receipt)
    W,V,H=[],[],[]
    for m in (1,2):
        C,ids=weight_context(root,m,r['contract']['accepted_preceding_8to10_sha256'],h)
        s=scratch/f'mesh{m}'
        have=list(sorted(s.glob('upper-*.json')))
        expected=[f'upper-{j:03d}-{i:02d}.json' for j in ids for i in range(C[0]['mesh'][0])]
        if [p.name for p in have]!=expected:
            raise ArithmeticError('The exact complete final-gap filename grid is mandatory')
        with (s/'worker.lock').open('a+b') as f:
            fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
            pair=[panel(root,m,s,j,C,False) for j in ids]
            W.append(np.array([z[0] for z in pair]))
            occ=np.array([z[1] for z in pair])
            V.append(np.stack([strip(W[-1][:,i],occ) for i in range(3)],axis=1))
            H.append({p.name:digest(p.read_bytes()) for p in have})
    mass=C[0]['scalar_mass']
    diffs=[gate(*z,mass) for z in (W,V)]
    p=json.loads(prior_receipt.read_bytes())
    n=F(p['n'])
    low,high=np.minimum(*W),np.maximum(*W)
    out=[]
    for i in range(3):
        l=sum(n*F(a)-F(b) for a,b in zip(low[:,i,2],high[:,i,1],strict=True))
        h0=sum(n*F(a)-F(b) for a,b in zip(high[:,i,2],low[:,i,1],strict=True))
        out.append(dict(exact_observed_bounds=[str(l),str(h0)],
                        enclosure=[nextafter(float(l),-inf),nextafter(float(h0),inf)],
                        sign=int(l>0)-int(h0<0)))
    return dict(q=[C[1][ids[0]],C[1][ids[-1]+1]],n=float(n),exact_native_panel_ids=ids,
                weighted_and_raw_max_observed_paired_drifts=diffs,
                weighted_totals=[totals(X).tolist() for X in W],raw_totals=[totals(X).tolist() for X in V],
                held_weighted_observed_net_bound_by_moment=out,canary_sha256=h,
                node_file_sha256=H,scope='Exact eight-panel D8 final gap only. No joined sign, wider aperture result, physical evolution or continuum claim.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','scratch','prior','prior_receipt','canary_dir','canary_receipt'):
        p.add_argument(name,type=Path)
    p.add_argument('mode',choices=('mesh1','mesh2','finish'))
    t=vars(p.parse_args()); mode=t.pop('mode')
    if mode=='finish':
        print(json.dumps(finish(**t),indent=2,allow_nan=False))
    else:
        work(**t,m=int(mode[-1]))
