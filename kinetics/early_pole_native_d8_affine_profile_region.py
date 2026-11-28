"""Two-dimensional finite profile constraint region from complete exact selected apertures."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import CellChart,DATE,SPECS,load,read as card
from early_pole_native_d8_central_mean_q import exact_rows
from early_pole_native_d8_central_exact_chart_comparison import run as central
from early_pole_native_d8_disjoint_held_signs import run as prior
from early_pole_native_d8_middle_first_q import older_rows
from early_pole_native_d8_middle_weighted_run import context,finish,panel
from early_pole_native_d8_planned_upper_real import INDICES,context as upper_context,reduce
from early_pole_native_d8_upper_checkpoint_pack import unpack
from early_pole_native_d8_upper_scalar_cross import older

from early_pole_native_d8_exact_affine_halfplanes import close

ORIGIN=F('8e-6')
SCALE=F('1e-5')
LEVELS=(2,4,8)


def reflect(edges,I):
    return [((F(float(edges[i]))+F(float(edges[i+1])))/2-ORIGIN)/SCALE for i in I]


def ledgers(A,B,r,n,pattern):
    if A.shape!=B.shape or A.shape!=(len(r),3,3) or np.min([A,B])<=0 or not np.isfinite([A,B]).all():
        raise ArithmeticError('Complete positive affine coefficients on both exact meshes required')
    L,H=np.minimum(A,B),np.maximum(A,B)
    for j in range(3):
        u,v=(L,H) if pattern>0 else (H,L)
        c=F(pattern)*sum(n*F(d)-F(b) for d,b in zip(u[:,j,2],v[:,j,1],strict=True))
        k=F(pattern)*n*sum(x*F(d) for x,d in zip(r,u[:,j,2],strict=True))
        a=F(pattern)*n*sum(F(d) for d in u[:,j,2])
        yield j,a,k,c-a


def signed(root,below,middle,core,exact_bin_sink=None,exact_panel_sink=None):
    old=prior(root)
    q=[old['central_q'],[5e-6,8e-6],old['upper_q']]
    n=F(old['held_occupation'])
    b=core.read_bytes()
    formal=json.loads(b)
    if json.loads(json.dumps(finish(below,middle),allow_nan=False))!=formal or formal['q']!=q[1] or F(formal['n'])!=n:
        raise ArithmeticError('Need both independently accepted whole middle meshes')
    centrals=[root/f'fine-d8-central-cold-stock-mesh{x}-{DATE}.jsonl.gz' for x in (1,2)]
    C=(root/f'early-pole-native-d8-central-exact-chart-comparison-{DATE}.json').read_bytes()
    if json.loads(json.dumps(central(root,centrals),allow_nan=False))!=json.loads(C):
        raise ArithmeticError('Exact archived central gate must replay')
    result=[]
    with TemporaryDirectory() as t:
        W=Path(t)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',W/f'mesh{m}',m)
        U=(root/f'early-pole-native-d8-planned-upper-real-{DATE}.json').read_bytes()
        if json.loads(json.dumps(reduce(root,W),allow_nan=False))!=json.loads(U):
            raise ArithmeticError('Exact archived upper gate must replay')
        for m in (1,2):
            a=exact_rows(root,centrals[m-1],m)
            X,T=context(below,m)
            y=[dict(bounds=X[1][j:j+2],coeff=panel(below,m,middle/f'mesh{m}',j,X,False)[0].tolist())
               for j in T['exact_clipped_panel_ids']]
            mid=older_rows(below,m)+[y]
            Z=upper_context(root,m)
            hi=[dict(bounds=Z[1][j:j+2],coeff=panel(root,m,W/f'mesh{m}',j,Z,False)[0].tolist()) for j in INDICES]
            high=[older(root,k,m,W) for k in (2,4)]+[hi]
            result.append([a,mid,high])
    e=None
    for k in LEVELS:
        c,_=card(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        G=CellChart(load('fine')[0],SPECS['fine'],k,c['reference_x']).ds.ed
        if e is not None and not np.array_equal(e,G):
            raise ArithmeticError('Need one identical scalar histogram across all held charts')
        e=G
    checks=[]
    used=set()
    counts=[]
    bin_rows=[]
    for i,span in enumerate(q):
        amount=[]
        for j,k in enumerate(LEVELS):
            a,b=result[0][i][j],result[1][i][j]
            xa,xb=[[z['bounds'] for z in x] for x in (a,b)]
            if xa!=xb or xa[0][0]!=span[0] or xa[-1][1]!=span[1] or any(u[1]!=v[0] for u,v in zip(xa[:-1],xa[1:],strict=True)):
                raise ArithmeticError('The selected aperture must reclose exactly with no hidden gaps')
            I=list(map(int,address(e,xa)));used.update(I);amount.append(len(I))
            r=reflect(e,I)
            s=1 if k!=2 and i!=2 else -1
            A,B=(np.array([z['coeff'] for z in p]) for p in (a,b))
            if exact_panel_sink is not None:
                exact_panel_sink(span,k,tuple(tuple(z) for z in xa),A.copy(),B.copy(),tuple(I))
            for type_,a_s,k_s,c_s in ledgers(A,B,r,n,s):
                label=dict(level=k,moment=type_,q=span,required_sign=s)
                checks.append((label,a_s,k_s,c_s))
                if exact_bin_sink is not None:
                    held_grad=(np.minimum(A,B) if s>0 else np.maximum(A,B))[:,type_,2]
                    g={}
                    for index,d in zip(I,held_grad,strict=True):
                        g[index]=g.get(index,F(0))+s*n*F(d)
                    if sum(g.values())!=a_s:
                        raise ArithmeticError('Exact per-bin anchor coefficients fail to reclose')
                    if sum(g[i]*w for i,w in dict(zip(I,r,strict=True)).items())!=k_s:
                        raise ArithmeticError('Exact per-bin slope coefficients fail to reclose')
                    bin_rows.append((label,g,a_s+c_s))
        counts.append(amount)
    if exact_bin_sink is not None:
        exact_bin_sink([(i,F(float(e[i])),F(float(e[i+1]))) for i in sorted(used)],bin_rows)
    extra=[(dict(positive_scalar_bin_index=i),F(1),w,F(0)) for i,w in zip(sorted(used),reflect(e,sorted(used)),strict=True)]
    both=[]
    for js in ((0,),(0,1,2)):
        z=close(extra+[(x,y,k,c) for x,y,k,c in checks if x['moment'] in js])
        both.append(dict(moment_indices=list(js),**z))
    return dict(profile='n_j = n_held * (u + s * (bin_mid_q - 8e-6)/1e-5)',q=q,held_n=float(n),
                level_order=list(LEVELS),panel_counts_by_aperture=counts,shared_scalar_bins=sorted(used),
                exact_inequalities=[dict(label=label,a=str(a),b=str(b),c=str(c))
                                    for label,a,b,c in extra+checks],
                observed_affine_region_closures=both,verified_input_sha256=[sha256(x).hexdigest() for x in (C,U,core.read_bytes())],
                scope='One shared two-parameter finite scalar-bin profile with exact affine closed-region geometry. No arbitrary occupation profile, omitted q region, continuum error or physical distribution inferred.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for x in ('root','below','middle','core'):p.add_argument(x,type=Path)
    a=p.parse_args();print(json.dumps(signed(**vars(a)),indent=2,allow_nan=False))
