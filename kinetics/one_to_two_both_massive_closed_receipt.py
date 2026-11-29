"""Cross exact closed dual-mass histories with their matching held events."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_closed import DualMassClosed,admit

PIN='086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b'


def run(path,reference):
    b=reference.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Pinned dual mass held reference')
    rows=[]
    for u,r in zip((.001,.05),json.loads(b)['cases'],strict=True):
        k=DualMassClosed(u);q=k.k;n=k.n;seed=k.seed();expected=admit(k)
        values=[]
        for steps,j in zip((8000,16000),r['rows'],strict=True):
            f=path/f'u{u}-n{steps}.json'
            if not f.exists():f=path/f'u{str(u).lstrip("0")}-n{steps}.json'
            raw=f.read_bytes();z=json.loads(raw);id=z['identity'];a=z['clocks'];y=np.asarray(z['state'])
            if (id['scalar_over_M']!=u or id['steps']!=steps or id['closed_parent_shells']!=216
                or id['admission']!=expected or y.shape!=(696,) or not np.isfinite(y).all()
                or y.min()<0 or y[n:].max()>1 or [v['tGamma'] for v in a]!=[.01,.02]):
                raise ArithmeticError('Exact mass, parent count and released comparison states')
            N,D,P,E=k.balances(y-seed);dr,R,_=k.derivative(y)
            cold=float(np.sum(R[q.qphi<.003]));total=float(np.dot(q.phi_volume,dr[:n]))
            t=a[-1]
            if (max(abs(N+P),abs(D+P),abs(E),abs(N-t['scalar_N']),abs(total-t['total_N_rate']),
                   abs(cold-t['direct_cold_rate_q003']))>2e-12 or a[0]['entropy_increase']<=0
                or t['entropy_increase']<a[0]['entropy_increase']):
                raise ArithmeticError('Actual independent number, energy, signed rates and entropy')
            out=[]
            for v,h in zip(a,j['clocks'],strict=True):
                out.append(dict(clock=v['tGamma'],closed=v,held=h,
                                closed_over_held=v['scalar_N']/h['N'],
                                closed_over_held_cold_N=v['cold_N_q003']/h['cold_N_q003']))
            values.append(dict(steps=steps,raw_sha256=sha256(raw).hexdigest(),rows=out))
        drift=max(abs(a['closed'][key]/b['closed'][key]-1) for a,b in zip(values[0]['rows'],values[1]['rows'],strict=True)
                  for key in ('scalar_N','cold_N_q003'))
        if drift>1e-3:raise ArithmeticError('Clock refinement does not resolve counts')
        rows.append(dict(scalar_over_M=u,largest_relative_count_change=drift,cases=values))
    return dict(scope='Matched held and closed dual-mass numerical branches, fixed rest width and bath start.',
                held_reference_sha256=PIN,rows=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
