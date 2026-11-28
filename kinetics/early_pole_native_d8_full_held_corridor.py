"""Exact feasible constant held occupation on three admitted contiguous charts."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_native_cold_cross_factors import DATE
from early_pole_native_d8_affine_profile_region import signed as disjoint
from early_pole_native_d8_8to10_joined_companion import older_rows
from early_pole_native_d8_8to10_weighted_run import context as eight_context,finish as eight_finish
from early_pole_native_d8_last_upper_gap_older_plan import older as gap_older
from early_pole_native_d8_last_upper_gap_weighted import finish as gap_finish,weight_context
from early_pole_native_d8_planned_upper_real import panel

LEVELS=(2,4,8)
CUTS=[3e-6,5e-6,8e-6,1e-5,1.0689130895889085e-5,1.5e-5]
SPAN=[CUTS[0],CUTS[-1]]
AFFINE='1d761523417cc8f6c4f43a77c44636a3055eeaff0c1b04f1a07b4d2ee29bd409'
LOWER='e53f1794fe699864644d45ce639a0735ae41ff916c8b3622fe9aaac73ec4caff'
LAST='70a30cfd353cf221886cc1201e7089b15c3dc0d5869471e3d6fc081e6a6e0b7b'
JOIN='5716987fcea786b92fcbb72b434a482603b9c1212fafa9d30cf911fa7a2dfaeb'


def h(raw):
    return sha256(raw).hexdigest()


def receipt(p,digest=None):
    b=p.read_bytes()
    if digest is not None and h(b)!=digest:
        raise ArithmeticError('Require exact published input: '+p.name)
    return json.loads(b)


def outward(a,b):
    return [nextafter(float(a),-inf),nextafter(float(b),inf)]


def box(pairs):
    bounds=np.zeros((2,3,2),dtype=object)
    for k,A,B in pairs:
        if (A.shape!=B.shape or A.shape!=(len(k),3,3) or
            np.min([A,B])<=0 or not np.isfinite([A,B]).all()):
            raise ArithmeticError('Only exact positive same-panel paired coefficient arrays')
        for i,X in enumerate((np.minimum(A,B),np.maximum(A,B))):
            for j in range(3):
                for c in range(2):
                    bounds[i,j,c]+=sum(map(F,X[:,j,c+1]))
    return bounds


def assemble(pieces,n,previous):
    if sorted(pieces)!=list(LEVELS) or previous['exact_joined_q']!=SPAN or previous['common_held_n']!=float(n):
        raise ArithmeticError('Expected earlier admitted common full finite join')
    rows=[]
    for level in LEVELS:
        p=pieces[level]
        p.sort(key=lambda x:x[0][0][0])
        path=[a for Q,_,_ in p for a in Q]
        if (len(p)!=5 or [a[0][0] for a,_,_ in p]!=CUTS[:-1] or
            [a[-1][1] for a,_,_ in p]!=CUTS[1:] or
            any(x[1]!=y[0] for x,y in zip(path[:-1],path[1:],strict=True))):
            raise ArithmeticError('No inferred fragment, overlap, or unmeasured panel may enter the joined chart')
        y=box(p)
        S=-1 if level==2 else 1
        ref=next(x for x in previous['by_level'] if x['level']==level)['joined']
        out=[]
        for i in range(1 if level==2 else 3):
            (l,d),(u,D)=y[:,i,:]
            a,b=n*d-u,n*D-l
            t=[l/D,u/d]
            r=ref[i]['observed_held_box']
            if int(a>0)-int(b<0)!=S or not max(a,F(r[0]))<=min(b,F(r[1])):
                raise ArithmeticError(('Exact whole paired held-margin result does not reclose stored sum',level,i,a,b,r))
            out.append(dict(moment=i,required_sign=S,exact_held_number_energy_bounds=list(map(str,(a,b))),
                            observed_held_margin=outward(a,b),
                            exact_neutral_occupation_bounds=list(map(str,t)),
                            neutral_occupation_display=outward(*t)))
        rows.append(dict(level=level,panels_in_five_exact_bands=[len(q) for q,_,_ in p],observed_moments=out))
    combined=[]
    for n_m in (1,3):
        r=[dict(level=x['level'],**u) for x in rows for u in x['observed_moments'][:n_m]]
        lo=max((x for x in r if x['required_sign']==1),key=lambda x:F(x['exact_neutral_occupation_bounds'][1]))
        hi=min((x for x in r if x['required_sign']==-1),key=lambda x:F(x['exact_neutral_occupation_bounds'][0]))
        a=F(lo['exact_neutral_occupation_bounds'][1]); b=F(hi['exact_neutral_occupation_bounds'][0])
        if not 0<a<n<b:
            raise ArithmeticError('No strict common constant corridor for this requested observed sign pattern')
        combined.append(dict(moment_count_up_to=n_m,constant_open_occupation_exact=list(map(str,(a,b))),
                             inward_binary_display=[nextafter(float(a),inf),nextafter(float(b),-inf)],
                             relative_endpoints_vs_nominal=[float(a/n-1),float(b/n-1)],
                             lower_limiting_chart_moment=[lo['level'],lo['moment']],upper_limiting_chart_moment=[hi['level'],hi['moment']]))
    return rows,combined


def run(root,below,highroot,middle,middle_core,eight,high,canary,reference,prior_affine,coefficient_sink=None):
    pre=receipt(reference,JOIN)
    aff=receipt(prior_affine,AFFINE)
    by={k:[] for k in LEVELS}
    def sink(span,k,Q,A,B,I):
        by[k].append((Q,A,B))
    if json.loads(json.dumps(disjoint(root,below,middle,middle_core,exact_panel_sink=sink),allow_nan=False))!=aff:
        raise ArithmeticError('The complete earlier disjoint first, second and upper shapes must replay exactly')
    n=F(aff['held_n'])
    p=eight/f'early-pole-native-d8-8to10-weighted-only-{DATE}.json'
    r=high/f'early-pole-native-d8-last-upper-gap-only-{DATE}.json'
    z=canary/f'early-pole-native-d8-last-upper-gap-canary-{DATE}.json'
    A=receipt(p,LOWER)
    B=receipt(r,LAST)
    if (json.loads(json.dumps(eight_finish(below,eight/'restored'),allow_nan=False))!=A or
        json.loads(json.dumps(gap_finish(highroot,high/'restored',eight/'restored',p,canary/'canary',z),allow_nan=False))!=B):
        raise ArithmeticError('The two complete newly contiguous apertures must replay without substitutions')
    base=receipt(highroot/f'early-pole-native-d8-last-upper-gap-plan-{DATE}.json')
    older0=receipt(highroot/f'early-pole-native-d8-upper-exact-d2d4-reference-{DATE}.json')
    held=h(p.read_bytes()); ch=h(z.read_bytes())
    for i in (0,1):
        parts=[]
        for m in (1,2):
            if not i:
                old,n0=older_rows(below,m)
                C,P=eight_context(below,m)
                bins=P['exact_clipped_panel_ids']
                day=eight
            else:
                old=[]
                for k,path in zip((2,4),base['older_complete_archive_paths'],strict=True):
                    with TemporaryDirectory() as d:
                        buf=[]
                        if gap_older(highroot,k,m,Path(d),older0,selected_rows_sink=buf.extend)!=path[m-1]:
                            raise ArithmeticError('Old exact same-scope rows changed')
                    old.append(buf)
                C,bins=weight_context(highroot,m,held,ch)
                day=high
                n0=base['older_complete_archive_paths'][0][m-1]['held_occupation']
            if F(n0)!=n:
                raise ArithmeticError('All samples must keep the exact same held occupation')
            g=[dict(bounds=C[1][j:j+2],coeff=panel(highroot if i else below,m,day/'restored'/f'mesh{m}',j,C,False)[0]) for j in bins]
            parts.append(old+[g])
        for k,A0,B0 in zip(LEVELS,*parts,strict=True):
            Q=[tuple(t['bounds']) for t in A0]
            if Q!=[tuple(t['bounds']) for t in B0]:
                raise ArithmeticError('Use two entire exact matching panel partitions')
            by[k].append((Q,np.array([t['coeff'] for t in A0]),np.array([t['coeff'] for t in B0])))
    d,w=assemble(by,n,pre)
    if coefficient_sink is not None:
        coefficient_sink(by,n)
    return dict(scope='Strict constant-held numerical interval for explicitly matched [3,15] × 10^-6 paired finite charts. Not an evolved profile, continuum quadrature or spatial limit.',
                q=SPAN,exact_panel_piece_boundaries=CUTS,nominal_occupation=float(n),
                charts=d,constant_windows=w,previous_exact_join_sha256=JOIN)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for f in ('root','below','highroot','middle','middle_core','eight','high','canary','reference','prior_affine'):
        p.add_argument(f,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
