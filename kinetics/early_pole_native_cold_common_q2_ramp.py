"""Use positive archived moments to certify shared affine-in-q² profiles."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_common_profile_order import run as flat,shared_edges
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import selected


def center(q,m):
    return q*q/(np.hypot(q,m)+m)


def bracketing(x0,x1,mu,m,A,B):
    a=center(A,m)
    c=(B-A)*(B+A)
    def form(x):
        return (x-a)*(2*m+x+a)/c*np.array([1.,m+x,x])
    low=form(mu)
    high=((x1-mu)*form(x0)+(mu-x0)*form(x1))/(x1-x0)
    if np.any(high-low < -2e-15*np.maximum(abs(high),1e-40)):
        raise ArithmeticError('Convex chord must bound Jensen from above')
    return np.stack((low,np.maximum(low,high)))


def calc(path,edges,k):
    rows=read(path)
    m=rows[0]['scalar_mass']
    C=np.array([r['coeff'] for r in rows])
    if (np.any(C<=0.) or np.max(abs((m*C[:,0]+C[:,2])/C[:,1]-1.))>2e-13
        or np.max(abs((C[:,:,1]+C[:,:,2])/C[:,:,0]-1.))>5e-13):
        raise ArithmeticError('Need positive separate terms and compatible archived moments')
    inverse=np.array([fsum(C[:,i,1]) for i in range(3)])
    out=[]; witness=None; used=0
    for i,(a,b) in enumerate(zip(edges[:-1],edges[1:],strict=True)):
        F=[]; B=[]; S=[]; W=[]
        for row,M in zip(rows,C,strict=True):
            l,h=row['bounds']
            if not a<=l<h<=b:
                continue
            used+=1
            x0,x1=center(l,m),center(h,m)
            S.append(M[:,2])
            for col,G in ((0,F),(1,B)):
                mass=M[0,col]
                mu=M[2,col]/mass
                if not x0<=mu<=x1:
                    raise ArithmeticError('Positive means must lie inside exact panel support')
                r=mass*bracketing(x0,x1,mu,m,a,b)
                p=4e-15*M[:,col]
                G.append(np.stack((r+np.stack((-p,p)),M[:,col]-r[::-1]+np.stack((-p,p)))))
            if i==1:
                # Positive slope moment-only toy: point at the mean for D2,
                # a mean-preserving endpoint mixture for D4. Choose independent
                # positive inverse at its mean, and define forward as S+B.
                v,bv=M[2,2]/M[0,2],M[2,1]/M[0,1]
                if not (x0<v<x1 and x0<bv<x1):
                    raise ArithmeticError('Witness moment must lie inside the panel')
                g=bracketing(x0,x1,v,m,a,b)[0 if k==2 else 1,2]
                W.append(M[2,2]-M[0,2]*g)
        if not S:
            raise ArithmeticError('Empty shared interval')
        f,bv=[np.sum(v,axis=0) for v in (F,B)]
        avg=np.stack((f[:,0]-bv[:,1],f[:,1]-bv[:,0]),axis=1)/inverse
        out.append((avg,np.sum(S,axis=0)/inverse))
        if i==1:
            witness=1.9*fsum(W)/inverse[2]-1.
    if used!=len(rows):
        raise ArithmeticError('Count every exact panel once')
    return np.array([x[0] for x in out]),np.array([x[1] for x in out]),witness


def run(root):
    p=root/f'early-pole-native-cold-common-profile-order-{DATE}.json'
    raw=p.read_bytes()
    prior=json.loads(raw)
    if flat(root)!=prior:
        raise ArithmeticError('Exact flat shared interval reference must replay')
    edges=prior['shared_edges']
    records=[]
    for m in (1,2):
        with TemporaryDirectory() as t:
            w=Path(t)
            L,O,Q,B,H,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',m)
            A,F=w/'a',w/'f'
            merge(O,L,Q,A);merge(A,B,H,F)
            selected(root,m,w,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
            C=[F,w/f'full-{m}.jsonl']
            if shared_edges([read(f) for f in C])!=edges:
                raise ArithmeticError('Existing exact shared profile bins changed')
            records.append([calc(f,edges,k) for f,k in zip(C,(2,4),strict=True)])
    A=np.asarray([[q[0] for q in m] for m in records])
    S=np.asarray([[q[1] for q in m] for m in records])
    lo,hi=A[:,:,:,:,0,:].min(axis=0),A[:,:,:,:,1,:].max(axis=0)
    if np.any(lo<=0.):
        raise ArithmeticError('Every separately bounded ramp gain must be positive')
    ratio=hi[0]/lo[1]
    maximum=ratio.max(axis=(0,1))
    gap=S[:,1,:,2].min(axis=0)-S[:,0,:,2].max(axis=0)
    gapR=lo[1,:,:,2]-hi[0,:,:,2]
    if np.any(gap<=0.) or max(maximum[:2])>=1.:
        raise ArithmeticError('Expected exact flat and unrestricted number/full-energy ordering')
    caps=1+gap[:,None]/np.where(gapR<0.,-gapR,np.inf)
    caps=np.where(gapR<0.,caps,np.inf)
    m=np.min(caps,axis=0)
    failed=np.argwhere(gapR<0.).tolist()
    if failed!=[[0,0],[0,1],[1,0],[1,1],[2,1]]:
        raise ArithmeticError('Unexpected underconstrained centered check')
    W=[[q[2] for q in r] for r in records]
    if any(not x>0.>y for x,y in W):
        raise ArithmeticError('The designated moment-only centered reversal must reproduce')
    return dict(edges=edges,ratio_upper_rising_then_falling_by_bin=ratio.tolist(),
                whole_ratio_upper_number_total_and_centered=maximum.tolist(),
                centered_uniform_contrast_rising_and_falling=m.tolist(),
                centered_uncertified_bin_direction_pairs=failed,
                centered_toy_second_bin_falling_height=1.9,centered_toy_relative_nets_D2_D4_by_mesh=W,
                input_sha256=hashlib.sha256(raw).hexdigest(),
                scope='Common nonnegative profiles affine in q² on each exact interval. Centered large-ramp counterexample is only compatible-moment atomic data, not the observed numerical kernel or a physical occupation.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
