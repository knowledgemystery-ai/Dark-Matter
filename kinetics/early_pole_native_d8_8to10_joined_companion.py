"""Re-evaluate the held 8–10 band, with optional exact adjacent lower union."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import selected
from early_pole_native_d8_8to10_plan import Q
from early_pole_native_d8_8to10_weighted_run import context,finish,panel


def older_rows(r,m):
    with TemporaryDirectory() as t:
        w=Path(t)
        l,o,p,j,k,n=prepare(r,r/f'd2-exact-partition-patches-{DATE}',m)
        a,b=w/'start.jsonl',w/'stock-full.jsonl'
        merge(o,l,p,a);merge(a,j,k,b)
        selected(r,m,w,n,r/f'cold-lowest-exact-aperture-patches-{DATE}')
        G=[[z for z in read(x) if Q[0]<=z['bounds'][0]<z['bounds'][1]<=Q[1]]
           for x in (b,w/f'full-{m}.jsonl')]
    if list(map(len,G))!=[7,17]:
        raise ArithmeticError('The archived D2 and D4 host counts changed')
    for x in G:
        if (x[0]['bounds'][0]!=Q[0] or x[-1]['bounds'][1]!=Q[1] or
            any(a['bounds'][1]!=b['bounds'][0] for a,b in zip(x[:-1],x[1:],strict=True))):
            raise ArithmeticError('The earlier chart must reclose the exact adjacent aperture')
    return G,n


def widen(l,h):
    return [nextafter(float(l),-inf),nextafter(float(h),inf)]


def bounds(A,B,n):
    if A.shape!=B.shape or A.shape[1:]!=(3,3) or np.min([A,B])<=0 or not np.isfinite([A,B]).all():
        raise ArithmeticError('Positive and finite observed paired panel estimates compulsory')
    a,b=np.minimum(A,B),np.maximum(A,B)
    u,v=[[[sum(map(F,q[:,i,j])) for j in range(3)] for i in range(3)] for q in (a,b)]
    out=[]
    for (A,B,D),(a,b,d) in zip(u,v,strict=True):
        lo,hi=n*D-b,n*d-B
        out.append(dict(held_net_bounds=widen(lo,hi),net_sign=int(lo>0)-int(hi<0),
                        neutral_n_bounds=widen(B/d,b/D),
                        forward_interval=widen(A,a),inverse_interval=widen(B,b)))
    return out


def run(root,scratch,core,previous):
    b=core.read_bytes()
    a=json.loads(b)
    if json.loads(json.dumps(finish(root,scratch),allow_nan=False))!=a or a['q']!=Q:
        raise ArithmeticError('Require both whole original 8-to-10 scopes to pass')
    p=previous.read_bytes()
    z=json.loads(p)
    n=a['n']
    if z['aperture']!=[3e-6,Q[0]] or z['held_occupation']!=n:
        raise ArithmeticError('Only append to the same exact contiguous central/middle union')
    data=[]
    for m in (1,2):
        old,n0=older_rows(root,m)
        C,P=context(root,m)
        if n!=n0 or P['held_occupation']!=n:
            raise ArithmeticError('Same held occupation required')
        cur=[panel(root,m,scratch/f'mesh{m}',j,C,False)[0] for j in P['exact_clipped_panel_ids']]
        data.append([[np.array([r['coeff'] for r in q]) for q in old]+[np.array(cur)],P])
    v=[]
    for k,x,y,j in zip((2,4,8),data[0][0],data[1][0],z['by_level'],strict=True):
        lim=bounds(x,y,F(n))
        single=lim[0]['held_net_bounds']
        reference=data[0][1]['older_held_number_boxes'][k//2-1] if k<8 else a['held_net_8to10_D8']
        if max(single[0],reference[0])>min(single[1],reference[1]) or j['level']!=k:
            raise ArithmeticError('Independent original number intervals disagree')
        Z=[j['number_held_net_union_box']] if k==2 else [p['box'] for p in j['independent_gross_held_net_moment_unions']]
        t=[widen(F(q[0])+F(s['held_net_bounds'][0]),F(q[1])+F(s['held_net_bounds'][1]))
           for q,s in zip(Z,lim[:len(Z)],strict=True)]
        v.append(dict(level=k,observed_per_moment=lim,contiguous_3to10_net_boxes=t,
                      contiguous_3to10_net_signs=[int(a>0)-int(b<0) for a,b in t]))
    return dict(fixed_occupation=n,aperture=Q,contiguous_union=[3e-6,Q[1]],
                moments=['number','scalar_energy','centered_scalar_energy'],levels=v,
                accepted_8to10_core_sha256=sha256(b).hexdigest(),prior_3to8_union_sha256=sha256(p).hexdigest(),
                scope='Exact held panels and their contiguous [3,10] union only. No gap, below-3 or upper raw band, continuum error or physical occupation inference.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','scratch','core','previous'):p.add_argument(k,type=Path)
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
