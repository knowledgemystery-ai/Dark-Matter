"""Strict common constant occupation preserving all admitted finite subband signs."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

from early_pole_native_d8_full_held_corridor import CUTS,box,run as full

BASE='8a12a00603c8d68e2213d27d20e6aa5ba0e39f6e40aeeb431d41210949131708'


def band_row(b,m,level,q,n):
    (B0,D0),(B1,D1)=b[:,m,:]
    a=n*D0-B1
    z=n*D1-B0
    if not 0<B0<=B1 or not 0<D0<=D1 or not (a>0 or z<0):
        raise ArithmeticError(('All five scopes need definite original signs',level,q,m,a,z))
    x,y=B0/D1,B1/D0
    return dict(level=level,q=q,moment=m,held_sign=int(a>0)-int(z<0),
                neutrality_exact=[str(x),str(y)],held_net_exact=[str(a),str(z)])


def constrain(rows,n):
    L=max((r for r in rows if r['held_sign']>0),key=lambda r:F(r['neutrality_exact'][1]))
    R=min((r for r in rows if r['held_sign']<0),key=lambda r:F(r['neutrality_exact'][0]))
    a,b=F(L['neutrality_exact'][1]),F(R['neutrality_exact'][0])
    if not 0<a<n<b:
        raise ArithmeticError('No shared strict domain preserves every admitted original sign')
    fmt=lambda z:{k:z[k] for k in ('level','q','moment','held_sign')}
    return dict(shared_open_occupation_exact=[str(a),str(b)],display=[nextafter(float(a),inf),nextafter(float(b),-inf)],
                fractional_deviation_from_nominal=[float(a/n-1),float(b/n-1)],
                lower_constraint=fmt(L),upper_constraint=fmt(R))


def run(baseline,**kwargs):
    a=baseline.read_bytes()
    if sha256(a).hexdigest()!=BASE:
        raise ArithmeticError('Use the original exact whole-range control')
    old=json.loads(a)
    c={}
    def sink(parts,n):
        for k,p in parts.items():
            for row in p:
                q=[row[0][0][0],row[0][-1][-1]]
                level=c.setdefault(k,[])
                level.extend(band_row(box([row]),i,k,q,n) for i in range(1 if k==2 else 3))
    re=full(**kwargs,coefficient_sink=sink)
    if json.loads(json.dumps(re,allow_nan=False))!=old:
        raise ArithmeticError('The previous whole-range receipt must exactly reclose')
    n=F(old['nominal_occupation'])
    out=[]
    for j in (1,3):
        w=constrain([r for p in c.values() for r in p if r['moment']<j],n)
        ab=tuple(map(F,w['shared_open_occupation_exact']))
        W=next(t for t in old['constant_windows'] if t['moment_count_up_to']==j)
        fullab=tuple(map(F,W['constant_open_occupation_exact']))
        if not fullab[0]<=ab[0]<ab[1]<=fullab[1]:
            raise ArithmeticError('Local constraints should imply the whole signed controls')
        out.append(dict(moment_count_up_to=j,**w,
                        width_as_fraction_of_whole_sign_window=float((ab[1]-ab[0])/(fullab[1]-fullab[0]))))
    return dict(scope='Finite paired [3,15] observed boxes in five independently validated q bands; preserve each original sign, not merely the integrated sum. No arbitrary profile or continuum inference.',
                q_band_edges=CUTS,nominal_occupation=float(n),moment_order=['number','scalar energy','centered scalar energy'],
                chart_band_boxes=[dict(level=k,observations=p) for k,p in sorted(c.items())],
                common_constant_windows=out,exact_whole_reference_sha256=BASE)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('baseline','root','below','highroot','middle','middle_core','eight','high','canary','reference','prior_affine'):
        p.add_argument(key,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
