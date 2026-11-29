"""Verify the small negative endpoint rate on independent closed parent meshes."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_heavy_parent_ladder import HeavyParentLadder,admit

D='2026-11-29'
REF='be6274e33188ca2b64ccd6bfd9433385ac64e88c70b51fb98a8ff020be6185b0'


def read(path,sha=None):
    b=path.read_bytes();s=sha256(b).hexdigest()
    if sha is not None and sha!=s:raise ArithmeticError('Exact 216-shell reference required')
    return json.loads(b),s


def run(path,refs):
    ref,_=read(refs/f'one-to-two-both-massive-closed-{D}.json',REF);base=ref['rows'][1]['cases']
    out=[]
    for m in (144,300):
        k=HeavyParentLadder(m);a=k.k;n=a.nq;ad=admit(k);v=a.phi_volume;lo,hi=a.edges[:-1],a.edges[1:]
        w=np.maximum(np.minimum(hi,.003)**3-lo**3,0)/(hi**3-lo**3)
        def calc(y):
            f,r,_=k.derivative(y)
            return [float(w@(v*f[:n])),float(np.sum(r[a.qphi<.003])),float(v@f[:n])]
        co=[]
        for steps,b in zip((8000,16000),base,strict=True):
            z,s=read(path/f'parent{m}-n{steps}.json')
            y=np.asarray(z['state']);h=z['identity'];c=z['clocks']
            if (h['steps']!=steps or h['closed_parent_shells']!=m or h['admission']!=ad
                or y.shape!=(2*n+m,) or not np.isfinite(y).all() or y.min()<0 or y[n:].max()>1
                or [x['tGamma'] for x in c]!=[.01,.02]):
                raise ArithmeticError('Closed exact mother mesh with shared daughter event chart')
            N,D0,P,E=k.balances(y-k.seed());z0=calc(y);old=b['rows'][-1]['closed']
            if max(abs(N+P),abs(D0+P),abs(E),abs(c[-1]['scalar_N']-N),
                   abs(c[-1]['direct_cold_rate_q003']-z0[1]))>2e-12:
                raise ArithmeticError('Reproduce absolute energy ledger and direct cold derivative')
            # Compare a common knot from each exact time grid at t=.015.
            idx=3*steps//4;x,early=read(path/f'parent{m}-n{steps}-i{idx}.json')
            if x['step']!=idx or x['identity']!=h or x['clocks']!=[c[0]]:
                raise ArithmeticError('Same exact trajectory at interior comparison')
            z1=calc(np.asarray(x['state']))
            if max(abs(u-v) for u,v in zip(z1[:2],x['cut_rates'],strict=True))>2e-14:
                raise ArithmeticError('Exact sampled cold cut')
            co.append(dict(steps=steps,terminal_sha256=s,interior_sha256=early,
                           late_scalar_N=N,late_net_count_relative_to_216=N/old['scalar_N']-1,
                           cold_rate_change_relative_to_216=z0[1]/old['direct_cold_rate_q003']-1,
                           late_projected_direct_total=z0,at_0015_projected_direct_total=z1))
        out.append(dict(parent_receivers=m,cases=co))
    return dict(scope='Only the heavy-scalar closed parent basis changes, not the event quadrature or daughters.',
                original_216_receipt_sha256=REF,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('refs',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
