"""Locate robust local signs without interpreting between native panel edges."""
import argparse
from fractions import Fraction as F
import json
from math import inf,nextafter
from pathlib import Path

import numpy as np

from early_pole_native_d8_affine_profile_region import signed
from early_pole_native_d8_planned_upper_real import digest


def sign(a,b):
    return int(a>0)-int(b<0)


def archive(a,b):
    return [str(a),str(b)]


def widen(a,b):
    return [nextafter(float(a),-inf),nextafter(float(b),inf)]


def show(bounds,A,B,n):
    if (A.shape!=B.shape or A.shape!=(len(bounds),3,3) or np.min([A,B])<=0
            or not np.isfinite([A,B]).all()
            or any(a[1]!=b[0] for a,b in zip(bounds[:-1],bounds[1:],strict=True))):
        raise ArithmeticError('Only one complete, exact and positive chart mesh pair allowed')
    L,H=np.minimum(A,B),np.maximum(A,B)
    out=[]
    for i in range(3):
        x=[(n*F(a)-F(b),n*F(c)-F(d)) for a,b,c,d in
           zip(L[:,i,2],H[:,i,1],H[:,i,2],L[:,i,1],strict=True)]
        rho,sigma=map(sum,zip(*x,strict=True))
        blocks=[]
        pref=[]
        lo=hi=F(0)
        l1lo=l1hi=F(0)
        for (a,b),(l,h) in zip(bounds,x,strict=True):
            s=sign(l,h)
            lo+=l
            hi+=h
            pref.append(sign(lo,hi))
            if s:
                l1lo+=min(abs(l),abs(h))
            l1hi+=max(abs(l),abs(h))
            if blocks and blocks[-1]['sign']==s:
                blocks[-1]['q'][1]=b
                blocks[-1]['count']+=1
            else:
                blocks.append(dict(q=[a,b],count=1,sign=s))
        s=sign(rho,sigma)
        tail=next((i for i,v in enumerate(pref) if v==s and all(t==s for t in pref[i:])),None) if s else None
        lower_cancellation=l1lo/max(abs(rho),abs(sigma)) if s else None
        upper_cancellation=l1hi/min(abs(rho),abs(sigma)) if s else None
        out.append(dict(moment=i,summed_paired_bounds=widen(rho,sigma),
                        summed_exact_rational_bounds=archive(rho,sigma),
                        sign=s,counts=[sum(t['count'] for t in blocks if t['sign']==j) for j in (-1,0,1)],
                        ordered_strict_panel_sign_blocks=blocks,
                        first_persistent_prefix_end_q=bounds[tail][1] if tail is not None else None,
                        cumulative_sign_by_q_edge=pref,
                        gross_absolute_panel_net_over_total_cancellation_enclosure=
                        widen(max(F(1),lower_cancellation),upper_cancellation) if s else None))
    return out


def shared_flip_windows(A,B,bounds,bins,n):
    """Exact occupation limits for simultaneous opposite signs on adjacent panels."""
    L,H=np.minimum(A,B),np.maximum(A,B)
    out=[]
    for j in range(len(bounds)-1):
        old=[]
        for i in range(3):
            old.append([sign(n*F(a)-F(b),n*F(c)-F(d))
                        for a,b,c,d in zip(L[j:j+2,i,2],H[j:j+2,i,1],
                                           H[j:j+2,i,2],L[j:j+2,i,1],strict=True)])
        if old[0] not in ([1,-1],[-1,1]) or any(t!=old[0] for t in old):
            continue
        a,b=(j,j+1) if old[0]==[1,-1] else (j+1,j)
        lo=max(F(u)/F(v) for u,v in zip(H[a,:,1],L[a,:,2],strict=True))
        hi=min(F(u)/F(v) for u,v in zip(L[b,:,1],H[b,:,2],strict=True))
        if not lo<n<hi:
            raise ArithmeticError('Declared common strict adjacent flip must contain the exact nominal value')
        q=[bounds[j][0],bounds[j][1],bounds[j+1][1]]
        out.append(dict(q_edges=q,moment_signs_in_left_right=old[0],
                        finite_scalar_bins=[bins[j],bins[j+1]],exact_occupation_interval=archive(lo,hi),
                        approximate_occupation_limits=[float(lo),float(hi)],
                        approximate_relative_hold_change_limits=[float(lo/n-1),float(hi/n-1)]))
    return out


def run(root,below,nodes,core,affine):
    whole=[]
    base=signed(root,below,nodes,core,exact_panel_sink=lambda *args: whole.append(args))
    a=affine.read_bytes()
    if (json.dumps(base,indent=2,allow_nan=False).encode()+b'\n'!=a or len(whole)!=9):
        raise ArithmeticError('Must reproduce all three chart pairs on each verified aperture')
    n=F(base['held_n'])
    z=[]
    for q,k,p,A,B,bins in whole:
        if tuple(q)!=(p[0][0],p[-1][1]):
            raise ArithmeticError('Only actual, independently accepted chart edges')
        rec=show(p,A,B,n)
        if [r['sign'] for r in rec]!=[1 if k!=2 and q!=base['q'][-1] else -1]*3:
            raise ArithmeticError('Panel sums must give all previously certified aggregate signs')
        z.append(dict(q=q,level=k,panel_edges=[p[0][0],*[v for _,v in p]],observed_moments=rec,adjacent_shared_strict_flips=shared_flip_windows(A,B,p,bins,n)))
    return dict(scope='Sign bounds from published paired finite-panel occupations at fixed n on previously verified disjoint apertures. Neither a pointwise zero, continuum quadrature uncertainty, nor an assertion about q gaps.',
                held_n=float(n),verified_affine_input_sha256=digest(a),
                moment_order=['number','scalar_energy','centered_scalar_energy'],count_order=[-1,0,1],paths=z)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','below','nodes','core','affine'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
