"""Independent five exact band normalized weighted ordering and raw counterexample."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from early_pole_native_cold_bose_reweight import address,strip
from early_pole_native_cold_cross_factors import DATE,CellChart,SPECS,load,read
from early_pole_native_d8_full_held_corridor import CUTS,run as admitted

BASE='8a12a00603c8d68e2213d27d20e6aa5ba0e39f6e40aeeb431d41210949131708'
TEST=F('6.1705004813e-7')
T=F(11,10)


def posboxes(A,B):
    return [[[sum(map(F,v[:,i,k])) for k in range(3)] for i in range(3)]
            for v in [np.minimum(A,B),np.maximum(A,B)]]


def normalized(parts):
    lower,upper=[[sum(a[i][j][1] for a in parts) for j in range(3)] for i in (0,1)]
    if min(lower)<=0:
        raise ArithmeticError('Strictly positive inverse whole-window normalization required')
    return [[[[v/B for v in row] for B,row in zip(up,part[i],strict=True)]
             for i,up in enumerate([upper,lower])] for part in parts]


def conditional(a,b,i):
    hi=[]; within=[]; residual=[]
    for x,y in zip(a,b,strict=True):
        F0,B0,S0=x[1][i]
        F1,B1,S1=y[0][i]
        # For within-band variation use separate strictly positive gross measures.
        if min(S1,F1,T*F0-x[0][i][1],F1-T*y[1][i][1])<=0:
            raise ArithmeticError('The configured observed normalized slope gate is underresolved')
        hi.append(S0/S1)
        within.append((F1+x[0][i][1])/(F0+y[1][i][1]))
        residual.append((T*F0-x[0][i][1])/(F1-T*y[1][i][1]))
    if max(hi)>=1 or min(within)<=T or max(residual)>=1:
        raise ArithmeticError('Observed weighted ordering or independent positive-measure check failed')
    return dict(moment=i,constant_ratio_exact=str(max(hi)),constant_ratio_display=float(max(hi)),
                constant_limiting_band=hi.index(max(hi)),
                within_band_multiplicative_sufficient_exact=str(min(within)),
                within_band_multiplicative_sufficient_display=float(min(within)),
                lower_margin_at_1p10_if_newer_net_nonpositive=float(1-max(residual)))


def run(baseline,**args):
    orig=baseline.read_bytes()
    if sha256(orig).hexdigest()!=BASE:
        raise ArithmeticError('Only the exact previously reclosed whole-window receipt')
    parts={}
    def take(x,n):
        parts.update(x)
    if json.loads(json.dumps(admitted(**args,coefficient_sink=take),allow_nan=False))!=json.loads(orig):
        raise ArithmeticError('Earlier whole finite support and sign receipt must reclose')
    N={};U={}
    for k in (2,4,8):
        root=args['root']
        c,_=read(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        d=CellChart(load('fine')[0],SPECS['fine'],k,c['reference_x'])
        f=np.asarray(c['endpoint_occupation'][:d.ns])
        w=[];u=[]
        for Q,A,B in parts[k]:
            if max(float(np.max(abs((a[:,:,1]+a[:,:,2])/a[:,:,0]-1.))) for a in (A,B))>7e-13:
                raise ArithmeticError('Positive paired native gross decomposition did not close')
            w.append(posboxes(A,B))
            z=address(d.ds.ed,Q)
            U0,V0=[np.stack([strip(a[:,j],f[z]) for j in range(3)],axis=1) for a in (A,B)]
            u.append(posboxes(U0,V0))
        N[k]=normalized(w);U[k]=normalized(u)
    c=[]
    for g,k,j in ((2,4,(0,)),(4,8,(0,1,2))):
        c.append(dict(older=g,newer=k,comparisons=[conditional(N[g],N[k],i) for i in j]))
    r=[]
    for k in (4,8):
        l,u=U[k][0]
        x=[TEST*l[0][2]-1,TEST*u[0][2]-1]
        r.append(dict(level=k,exact_normalized_net=list(map(str,x)),observed_box=list(map(float,x))))
    if not r[0]['observed_box'][0]>0>r[1]['observed_box'][1]:
        raise ArithmeticError('The exact unweighted sample did not supply the intended counterexample')
    return dict(scope='Held positive-measure comparison on matched finite five-band panels, and one unweighted counterexample. Neither continuum, other supports, nor physical population.',
                exact_bands=[list(x) for x in zip(CUTS[:-1],CUTS[1:],strict=True)],
                within_band_test_ratio=str(T),weighted_orderings=c,raw_central_only_target=str(TEST),
                raw_central_test=r,earlier_complete_corridor_sha256=BASE)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for f in ('baseline','root','below','highroot','middle','middle_core','eight','high','canary','reference','prior_affine'):
        p.add_argument(f,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
