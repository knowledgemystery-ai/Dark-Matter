"""Exact six-band normalized gain ordering for shared constant-in-band profiles."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

OLD_LOCAL='f91753662840efb08214aff85fccb2662f1b2be07915580ccaf43eb4fdcd093f'
OLD_ORDER='b159aedbaf6ac1a71debc08176be01457cd4f70103d3f134cff30f7e478a9db9'
LOW24='d7f771d8df8740e51411e357f057a012c8d7cebae4f76fece936b31b025ca12e'
LOW8='f740e009f83c3b3f1d8f95a8fcd9a6f7b883fb8e6826ab385ef94203977966db'


def pin(path,want):
    b=path.read_bytes()
    if sha256(b).hexdigest()!=want: raise ArithmeticError('Require exact reference: '+path.name)
    return json.loads(b)


def recover(r,n):
    t,u=map(F,r['neutrality_exact'])
    x,y=map(F,r['held_net_exact'])
    if not 0<t<=u or x>y or not ((y<0 and n<t) or (x>0 and n>u)):
        raise ArithmeticError('Require a strictly identifiable observed ratio and nominal net')
    d,h=x/(n-u),y/(n-t)
    b,B=t*h,u*d
    if not 0<b<=B or not 0<d<=h or (n*d-B,n*h-b)!=(x,y):
        raise ArithmeticError('Original positive extrema failed exact affine reclosure')
    return (b,B),(d,h)


def compare(older,newer):
    if not older or len(older)!=len(newer):
        raise ArithmeticError('Only the same complete matched supports')
    blo=sum(b[0] for b,d in older)
    bhi=sum(b[1] for b,d in newer)
    r=[d[1]*bhi/(e[0]*blo) for (b,d),(B,e) in zip(older,newer,strict=True)]
    return r


def run(old_local,old_order,low24,low8):
    old=pin(old_local,OLD_LOCAL); ref=pin(old_order,OLD_ORDER)
    L=pin(low24,LOW24); R=pin(low8,LOW8)
    edges=old['q_band_edges']; ext=[1e-6,*edges]
    bands=[list(q) for q in zip(ext[:-1],ext[1:],strict=True)]
    n=F(old['nominal_occupation'])
    if not (L['q']==R['q']==bands[0] and
            L['same_held_occupation']==R['same_held_occupation']==float(n)):
        raise ArithmeticError('Changed chart coverage or held comparator')
    data={}
    for k,nm,ow,nw in zip((2,4,8),(1,3,3),old['chart_band_boxes'],[*L['charts'],R],strict=True):
        if not ow['level']==nw['level']==k: raise ArithmeticError('Chart identity changed')
        rows=nw['bands']; obs=ow['observations']
        if len(rows)!=nm or len(obs)!=5*nm: raise ArithmeticError('D2 stays number only')
        for j,b in enumerate(rows):
            hs=[r for r in obs if r['moment']==j]
            if b['moment']!=j or [r['q'] for r in hs]!=bands[1:]:
                raise ArithmeticError('All six exact bands and matching order required')
            B,D=[tuple(map(F,b[f])) for f in ('inverse_exact','slope_exact')]
            if not 0<B[0]<=B[1] or not 0<D[0]<=D[1]:
                raise ArithmeticError('Original lower affine measures not positive')
            data[k,j]=[(B,D),*[recover(r,n) for r in hs]]
    out=[]
    for a,b,js,r in zip((2,4),(4,8),((0,),(0,1,2)),ref['weighted_orderings'],strict=True):
        if (a,b)!=(r['older'],r['newer']): raise ArithmeticError('Expected original pairs')
        for j,prev in zip(js,r['comparisons'],strict=True):
            o,p=data[a,j],data[b,j]
            oldr=max(compare(o[1:],p[1:]))
            if oldr!=F(prev['constant_ratio_exact']) or prev['moment']!=j:
                raise ArithmeticError('Recovered extrema must reproduce the older normalized result exactly')
            rr=compare(o,p); hi=max(rr)
            um=max(rr[1:])
            if not 0<um<oldr<hi<1:
                raise ArithmeticError('Expected improved normalized older bands and limiting exact lowest band')
            out.append(dict(older=a,newer=b,moment=j,maximum_old_over_new_normalized_gain_exact=str(hi),
                maximum_old_over_new_normalized_gain=float(hi),limiting_band=bands[rr.index(hi)],
                ratio_bounds_by_band=list(map(str,rr)),previous_five_band_maximum=float(oldr),
                old_bands_with_new_normalization_maximum_exact=str(um),
                old_bands_with_new_normalization_maximum=float(um),
                guaranteed_older_normalized_loss_if_newer_nonpositive_exact=str(1-hi),
                guaranteed_older_normalized_loss_if_newer_nonpositive=float(1-hi)))
    return dict(scope='Weighted only, arbitrary common nonnegative profiles constant within each exact finite band. Zero-profile normalized nets tie at -1. Not absolute rates, in-band profile variation, or continuum.',
                q_bands=bands,orderings=out,exact_source_sha256=[OLD_LOCAL,OLD_ORDER,LOW24,LOW8])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('old_local','old_order','low24','low8'): p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
