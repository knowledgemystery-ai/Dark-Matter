"""Cross two parent receiver refinements against the recovered exact G240 reference."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_g240_parent_ladder import ParentLadder,admit

DATE='2026-11-29'
CLOSED='84e2754ec4e5c0510036429622f6abcd19342f61b707d3eddd1c496e8b4c36a6'
HELD='b02683955fc92c3a2dad01edd9ae6a02eef8b4560d3b85f5e0cb8a432c00a32f'


def read(f):
    b=f.read_bytes()
    return json.loads(b),sha256(b).hexdigest()


def run(path,reference):
    parent,c=read(reference/f'one-to-two-massive-donor-closed-g240-{DATE}.json')
    held,h=read(reference/f'one-to-two-massive-donor-adapted-grid-{DATE}.json')
    if (c,h)!=(CLOSED,HELD):
        raise ArithmeticError('Original live and held G240 comparison receipts required')
    raw={}
    for shells in (144,300):
        a=ParentLadder(shells);k=a.k;n=a.n;ad=admit(a)
        raw[shells]=[]
        for i,steps in enumerate((8000,16000)):
            z,s=read(path/f'pc{shells}-n{steps}.json')
            ident=z['identity'];t=z['clocks'];end=np.asarray(z['terminal_state'])
            if ((ident['parent_shells'],ident['steps'],ident['admission'])!=(shells,steps,ad)
                or [r['tGamma'] for r in t]!=[.01,.02] or end.shape!=(2*n+shells,)
                or not np.isfinite(end).all() or end.min()<0 or end[n:].max()>1):
                raise ArithmeticError('Exact charts, physical raw state and shared observation clocks')
            N,D,P,E=a.balances(end-a.seed());dr,rr,_=a.derivative(end)
            cold=float(np.sum(rr[k.qphi<.003]));total=float(np.dot(k.phi_volume,dr[:n]))
            if (max(abs(N+P),abs(D+P),abs(E),abs(N-t[-1]['N']),
                    abs(cold-t[-1]['direct_cold_slope']),abs(total-t[-1]['total_slope']))>2e-12
                or t[-1]['entropy_increase']<t[0]['entropy_increase'] or t[0]['entropy_increase']<0):
                raise ArithmeticError('Independent energy, paired counts, late signed rates and entropy')
            m=[]
            for x,y,w in zip(t,parent['cases'][i]['clocks'],held['rows']['2'][i]['clocks'],strict=True):
                m.append(dict(**x,closed_over_held=x['N']/w['N'],closed_relative_to_216=x['N']/y['N_closed_240']-1))
            raw[shells].append(dict(parent_shells=shells,steps=steps,raw_sha256=s,clocks=m))
    out=[]
    for k,v in raw.items():
        dt=max(abs(a['N']/b['N']-1) for a,b in zip(v[0]['clocks'],v[1]['clocks'],strict=True))
        out.append(dict(shells=k,time_refinement_max_N_change=dt,cases=v))
    return dict(scope='One fixed event chart, parent receiver only varied; signs are observations, not admission demands.',
                closed_anchor_sha256=c,held_anchor_sha256=h,alternatives=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path);p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
