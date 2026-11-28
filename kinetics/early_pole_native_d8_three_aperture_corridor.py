"""Exact observed common held n-pattern across three selected D8 apertures."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

import numpy as np

from early_pole_native_d8_disjoint_held_signs import run as two
from early_pole_native_d8_middle_first_q import older_rows
from early_pole_native_d8_middle_weighted_run import context,finish,panel


def observed(A,B,n):
    if A.shape!=B.shape or A.shape[1:]!=(3,3) or np.min([A,B])<=0 or not np.isfinite([A,B]).all():
        raise ArithmeticError('Require exact matched positive per-panel arrays')
    lo,hi=np.minimum(A,B),np.maximum(A,B)
    x=[[sum(map(F,t[:,i,j])) for j in range(3)] for t in (lo,hi) for i in range(3)]
    q=[(x[i][1]/x[3+i][2],x[3+i][1]/x[i][2]) for i in range(3)]
    roots=[[nextafter(float(u),-inf),nextafter(float(v),inf)] for u,v in q]
    return dict(roots=roots,signs=[int(n>v)-int(n<u) for u,v in q])


def middle(root,s,d8,n):
    q=[]
    for m in (1,2):
        old=[[x['coeff'] for x in J] for J in older_rows(root,m)]
        C,P=context(root,m)
        new=[panel(root,m,s/f'mesh{m}',a,C,False)[0] for a in P['exact_clipped_panel_ids']]
        q.append([np.asarray(J) for J in old+[new]])
    if [len(x) for x in q[0]]!=[10,24,52]:
        raise ArithmeticError('Expected the three exact archived panel families')
    return [observed(a,b,F(n)) for a,b in zip(*q,strict=True)]


def bounds(rows,q,n):
    lows=[]; highs=[]
    for k,c in zip((2,4,8),rows,strict=True):
        for m in (0,1,2):
            for label,v in enumerate(c):
                u,b=v['roots'][m]
                sign=v['signs'][m]
                if sign==1:
                    lows.append((b,k,m,label))
                elif sign==-1:
                    highs.append((u,k,m,label))
                else:
                    raise ArithmeticError('Cannot assign a strict pattern to an unresolved observed sign')
    out=[]
    for names in ((0,),(0,1,2)):
        a=max(v for v in lows if v[2] in names)
        b=min(v for v in highs if v[2] in names)
        if not a[0]<n<b[0]:
            raise ArithmeticError('Requested joint strict pattern is not supported')
        pack=lambda z:dict(value=z[0],level=z[1],moment=z[2],aperture=q[z[3]])
        out.append(dict(moment_indices=list(names),strict_open_interval=[a[0],b[0]],
                        lower_limit=pack(a),upper_limit=pack(b)))
    return out


def run(root,exact_middle,scratch,core):
    R=core.read_bytes()
    a=json.loads(R)
    if json.loads(json.dumps(finish(exact_middle,scratch),allow_nan=False))!=a:
        raise ArithmeticError('Use only a complete admitted middle archive')
    prior=two(root)
    n=prior['held_occupation']
    q=[prior['central_q'],a['q'],prior['upper_q']]
    if n!=a['n'] or not q[0][1]==q[1][0]<q[1][1]<q[2][0]:
        raise ArithmeticError('No filling a gap or shifting the common held probe')
    mid=middle(exact_middle,scratch,a,n)
    z=[]
    for k,m in zip(prior['charts'],mid,strict=True):
        if m['signs']!=([-1]*3 if k['level']==2 else [1]*3):
            raise ArithmeticError('Unexpected middle pattern under independent panel extrema')
        old=[]
        for i in ('central_weighted','upper_weighted'):
            u=k[i]
            old.append(dict(roots=[[nextafter(x,-inf),nextafter(y,inf)] for x,y in u['roots']], signs=u['signs']))
        z.append([old[0],m,old[1]])
    b=bounds(z,q,n)
    for f,g in zip(prior['common_pattern_corridors'],b,strict=True):
        if not f['strict_n_interval'][0]<=g['strict_open_interval'][0]<n<g['strict_open_interval'][1]<=f['strict_n_interval'][1]:
            raise ArithmeticError('Adding exact constraints cannot widen the previous observed band intersection')
    return dict(apertures=q,held_n=n,pattern_by_level_and_aperture=z,corridors=b,
                middle_core_sha256=sha256(R).hexdigest(),prior_two_aperture_sha256=prior['accepted_comparison_sha256'],
                scope='Strict fixed constant n pattern across three separate observed weighted apertures only. The upper gap and all external q are unclaimed; no physical or continuum bounds.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('root','exact_middle','scratch','core'):p.add_argument(x,type=Path)
    z=p.parse_args();print(json.dumps(run(**vars(z)),indent=2,allow_nan=False))
