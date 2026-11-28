"""Predeclared two-order numerical checks at two new q values in an old bracket."""
import argparse
import fcntl
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np

from early_pole_native_d8_upper_same_q_angle import ANGLE,K,angle,digest,freeze,result,transverse_real_pauli,wire

PAIR='df37d0b723da9cefb2b1426895f615b3601df6e27de6ef666dc7cabea1ac6e8c'


def plan(root,signed,donor,paired,older):
    d=paired.read_bytes()
    if digest(d)!=PAIR or not json.loads(d)['accepted']:
        raise ArithmeticError('Use the accepted original higher-order two-point receipt')
    nodes=json.loads(d)['observed']
    M,c,n,X=freeze(root,signed,donor)
    q0,q1=[F(t['node']) for t in X]
    f=F(X[0]['positive_native_donor'])
    if f!=F(X[1]['positive_native_donor']):
        raise ArithmeticError('Only one fixed bin can be tested')
    r=[]
    for z,t in zip(X,nodes,strict=True):
        b=(older/f"{z['side']}.json").read_bytes()
        value=json.loads(b)
        if (digest(b)!=t['complete_archive_sha256'] or value['record']['contract']!=z
                or value['sha256']!=digest(wire(value['record']))):
            raise ArithmeticError('Original fixed-q higher order cannot be replaced')
        r.append(result(value['record']['refined_angle'],f))
    p=q0+(n-r[0])/(r[1]-r[0])*(q1-q0)
    width=(q1-q0)/16
    q=[float(p-width),float(p+width)]
    if not q0<F(q[0])<F(q[1])<q1:
        raise ArithmeticError('Linear candidate and symmetric prescribed excursion must stay inside old bracket')
    return dict(exact_prior_bracket=[str(q0),str(q1)],inner_q=q,same_bin_positive_donor=str(f),
                expected_profile_target=str(n),angular_meshes=[M['mesh'][1:],ANGLE],
                frozen_probe_source_sha256=digest(Path(__file__).read_bytes()),
                input_pair_sha256=PAIR,
                scope='Two new prespecified numerical abscissas only, not interpolation as proof of a physical root.'),M,c


def calculate(data,M,c,work,side):
    i=('left','right').index(side)
    q=data['inner_q'][i]
    work.mkdir(parents=True,exist_ok=True)
    f=work/f'{side}.json'
    with (work/f'{side}.lock').open('a+b') as l:
        fcntl.flock(l.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        if f.exists():
            a=json.loads(f.read_bytes())
            if a['record']['contract']!=data or a['record']['side']!=side or a['sha256']!=digest(wire(a['record'])):
                raise ArithmeticError('Frozen new point no longer matches its original record')
            return a['record']
        z=[]
        for outer,inner,az in data['angular_meshes']:
            x=angle(c['charges'],K,M['omega'],M['residue'],np.hypot(q,M['scalar_mass']),'T',outer,(inner,az),q,
                    occupation_callbacks=c['callbacks'],mirror_azimuth=True,transverse_vertex_kernel=transverse_real_pauli)[0]
            z.append(x.tolist())
        h,n=F(data['same_bin_positive_donor']),F(data['expected_profile_target'])
        T=[result(a,h) for a in z]
        A=[(F(a[0])+h*F(a[2]),h*F(a[1])) for a in z]
        l=n*min(x for x,_ in A)-max(y for _,y in A)
        r=n*max(x for x,_ in A)-min(y for _,y in A)
        drift=max(abs(F(x)/F(y)-1) for x,y in zip(*z,strict=True))
        a=dict(contract=data,side=side,raw_angular_values=z,thresholds=list(map(float,T)),
               exact_signed_bounds=[str(l),str(r)],sign=int(l>0)-int(r<0),
               observed_gross_max_relative_difference=float(drift),passes_gate=drift<=F('6e-5'))
        t=f.with_suffix('.tmp');t.write_bytes(wire(dict(record=a,sha256=digest(wire(a))))+b'\n');t.replace(f)
        return a


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','signed','donor','paired','older','work'):
        p.add_argument(k,type=Path)
    p.add_argument('mode',choices=('plan','left','right'))
    a=p.parse_args()
    x,M,c=plan(a.root,a.signed,a.donor,a.paired,a.older)
    print(json.dumps(x if a.mode=='plan' else calculate(x,M,c,a.work,a.mode),indent=2,allow_nan=False))
