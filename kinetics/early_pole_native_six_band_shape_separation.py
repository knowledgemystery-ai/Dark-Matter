"""Compare finite normalized inverse and slope shape by exact six-bin TV boxes."""
import argparse
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

from early_pole_native_six_band_normalized_order import (
    OLD_LOCAL, LOW24, LOW8, pin, recover,
)
NORM='c5b0a1694bf2f1cd4e70b19274e37330c4bbf076f763a8a2bae59a3c42b05ded'


def prob(weights,subset):
    I=set(subset)
    low,high=(sum(weights[i][j] for i in I) for j in (0,1))
    J=set(range(len(weights)))-I
    a,b=(sum(weights[i][j] for i in J) for j in (0,1))
    if low>high or a>b or min(low,a)<0 or low+a<=0:
        raise ArithmeticError('Require a strictly positive total and ordered observed boxes')
    return low/(low+b),high/(high+a)


def tv(x,y):
    if not x or len(x)!=len(y) or any(not 0<a<=b for a,b in [*x,*y]):
        raise ArithmeticError('Matched positive finite measures required')
    rows=[]
    for bits in product((0,1), repeat=len(x)):
        I=tuple(i for i,v in enumerate(bits) if v)
        a,b=prob(x,I); c,d=prob(y,I)
        rows.append((a-d,b-c,I))
    low=max(rows,key=lambda r:r[0]); high=max(rows,key=lambda r:r[1])
    pos=[]; neg=[]
    for i in range(len(x)):
        a,b=prob(x,(i,));c,d=prob(y,(i,))
        if a>d: pos.append(i)
        elif b<c: neg.append(i)
    return (low[0],high[1]),low[2],high[2],pos,neg


def run(local,low24,low8,normalized):
    a=pin(local,OLD_LOCAL); b=pin(low24,LOW24); c=pin(low8,LOW8); z=pin(normalized,NORM)
    e=[b['q'][0],*a['q_band_edges']]
    bands=[list(r) for r in zip(e[:-1],e[1:],strict=True)]
    n=F(a['nominal_occupation'])
    if (b['q']!=c['q'] or b['q']!=bands[0] or bands!=z['q_bands'] or
            not b['same_held_occupation']==c['same_held_occupation']==float(n)):
        raise ArithmeticError('Different exact q coverage or comparison reference')
    br={}
    for k,nm,l,u in zip((2,4,8),(1,3,3),[*b['charts'],c],a['chart_band_boxes'],strict=True):
        if not k==l['level']==u['level'] or len(l['bands'])!=nm:
            raise ArithmeticError('Unexpected chart or unsupported moments')
        for j,p in enumerate(l['bands']):
            r=[t for t in u['observations'] if t['moment']==j]
            if p['moment']!=j or [t['q'] for t in r]!=bands[1:]:
                raise ArithmeticError('All six bands must be matched before normalization')
            br[k,j]=[(tuple(map(F,p['inverse_exact'])),tuple(map(F,p['slope_exact']))),
                     *[recover(t,n) for t in r]]
    out=[]
    for p in z['orderings']:
        k,h,j=(p['older'],p['newer'],p['moment'])
        for measure,i in (('inverse',0),('affine_slope',1)):
            x,y=([r[i] for r in br[t,j]] for t in (k,h))
            (a,b),L,H,P,N=tv(x,y)
            if not 0<a<=b<1 or L!=H or tuple(P)!=L or len(P)+len(N)!=len(x):
                raise ArithmeticError('Current exact data must resolve all band mass shifts and their TV witness')
            out.append(dict(older=k,newer=h,moment=j,measure=measure,box_exact=list(map(str,(a,b))),
                            box=[float(a),float(b)],positive_older_minus_newer_bands=[bands[t] for t in P]))
    return dict(scope='Observed six-dimensional normalized band shapes only; no statement about between-node variation, convergence, or distribution dynamics.',
                q_bands=bands,results=out,exact_inputs=[OLD_LOCAL,LOW24,LOW8,NORM])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('local','low24','low8','normalized'): p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
