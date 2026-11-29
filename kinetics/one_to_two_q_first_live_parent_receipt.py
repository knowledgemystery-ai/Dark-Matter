"""Compare the completed three-species trajectory with exact held-parent endpoints."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed
from one_to_two_q_first_receiving_flow_receipt import rd

STATIC='7c9b07e9fa6a12ece0506a73a028b432e44184cd8aca3c721e829f8b44521405'
EARLY='f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82'
LATE='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'
PCUT=(0.,1.,2.,3.,4.,6.,9.,16.,32.)


def summarize(root,early,late,packed):
    h,_=rd(early,EARLY);p,_=rd(late,LATE)
    fixed={.01:h['comparisons'][1]['clocks'][-1]['generated'],.02:p['results'][0]['records'][-1]['n_generated']}
    k=build(2);a=Closed(k,216);n=k.nq
    z=a.seed();e=a.edges
    source=Path(Closed.step.__code__.co_filename)
    cases=[]
    for step in (8000,16000):
        f=root/(f'live-216-n{step}.json'+('.gz' if packed else ''))
        b,d=rd(f);j=b['identity'];y=np.asarray(b['terminal_state'])
        if ((j['static_sha256'],j['parent_shells'],j['steps'],j['configuration'])!=(STATIC,216,step,[180,.02,2000,45598])
           or j['source_sha256'].get(source.name)!=sha256(source.read_bytes()).hexdigest() or y.shape!=(576,)
           or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all()):
            raise ArithmeticError('Expected exact G180 daughters, 216-shell FD parent and quantum bounds')
        u,v,w,E=a.balances(y-z)
        clocks=b['clocks']
        if ([t['tGamma'] for t in clocks]!=[.01,.02] or u!=clocks[-1]['scalar_N']
                or max(abs(u+w),abs(v+w),abs(E))>2e-8*u):
            raise ArithmeticError('Raw end-state materially differs from stored two number and energy ledgers')
        P=z[2*n:]*a.volume;Z=(z[2*n:]-y[2*n:])*a.volume
        q=e[1:]**3-e[:-1]**3
        def cut(x):
            return np.maximum(np.minimum(x,e[1:])**3-e[:-1]**3,0)/q
        pBands=[]
        for x,xx in zip(PCUT[:-1],PCUT[1:],strict=True):
            w0=cut(xx)-cut(x)
            pBands.append(dict(p=[x,xx],parent_initial_N=float(np.dot(P,w0)),signed_parent_N_removed=float(np.dot(Z,w0)),net_fraction_removed=float(np.dot(Z,w0)/np.dot(P,w0))))
        if abs(sum(x['signed_parent_N_removed'] for x in pBands)+w)>2e-14:
            raise ArithmeticError('Signed parent-band partition fails integrated global ledger')
        row=[]
        for x in clocks:
            q=x['tGamma']
            if min(x['entropy_increase'],x['scalar_N'])<=0 or abs(x['scalar_N']/x['parent_decrease_N']-1.)>2e-8:
                raise ArithmeticError('Both closed checkpoints must obey number and entropy gates')
            row.append(dict(**x,held_parent_N=fixed[q],live_over_held=x['scalar_N']/fixed[q]))
        cases.append(dict(steps=step,raw_sha256=d,clocks=row,final_parent_number_ledger_by_band=pBands,
                          gross_energy_limiter_fraction=b['gross_energy_limiter_fraction']))
    return dict(scope='Closed parent numerical intervention, no refill or FRW and not spatially converged.',
                held_parent_receipts=[EARLY,LATE],exact_admission=STATIC,cases=cases,
                relative_late_number_timestep_change=abs(cases[0]['clocks'][-1]['scalar_N']/cases[1]['clocks'][-1]['scalar_N']-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for t in ('root','early','late'):p.add_argument(t,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(summarize(**vars(p.parse_args())),indent=2,allow_nan=False))
