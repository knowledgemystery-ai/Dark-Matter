"""Verify the near-zero cold sign across frozen and regenerated G360 charts."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_closed_grid360 import Closed360,signature,admit
from one_to_two_q_first_subshell_cdf_bounds import interval

D='2026-11-29'
PIN={'G240':'be6274e33188ca2b64ccd6bfd9433385ac64e88c70b51fb98a8ff020be6185b0',
     'fixed':'f09c229a7f0b1ef331fad4fe6ed06fa5c3ee7cb956560bae1b9c433296e8cfa8',
     'regenerated':'8d554d8da55b4631c43c7503a3b1bc792e8a5066597d17127665f7a55290a90d'}


def read(p,h=None):
    b=p.read_bytes()
    if p.suffix=='.gz':b=gzip.decompress(b)
    d=sha256(b).hexdigest()
    if h is not None and d!=h:raise ArithmeticError('Exact matched references')
    return json.loads(b),d


def run(path,refs):
    base=read(refs/f'one-to-two-both-massive-closed-{D}.json',PIN['G240'])[0]['rows'][1]['cases']
    frozen=read(refs/f'one-to-two-both-massive-fixed-event-g360-{D}.json',PIN['fixed'])[0]['cases'][1]
    remade=read(refs/f'one-to-two-both-massive-receiver-ladder-{D}.json',PIN['regenerated'])[0]['dual_mass_cases'][1]['receivers'][1]
    out=[]
    for mode,held in (('fixed',frozen),('regenerated',remade)):
        a=Closed360(mode);k=a.k;id0=admit(a)
        n=k.nq; v=k.phi_volume; z=k.edges
        part=np.maximum(np.minimum(.003,z[1:])**3-z[:-1]**3,0)/(z[1:]**3-z[:-1]**3)
        def rates(y):
            d,r,_=a.derivative(y)
            return [float(part@(v*d[:n])),float(np.sum(r[k.qphi<.003])),float(v@d[:n])]
        rows=[]
        for s,b,o in zip((8000,16000),base,held['cases'],strict=True):
            x,dig=read(path/f'{mode}-n{s}.json')
            h=x['identity'];u,t=x['clocks'];y=np.asarray(x['state'])
            if (h['event_sha256']!=signature(k) or h['admission']!=id0 or h['mode']!=mode
                or h['steps']!=s or h['receivers']!=360 or y.shape!=(936,) or not np.isfinite(y).all()
                or y.min()<0 or y[n:].max()>1 or [u['tGamma'],t['tGamma']]!=[.01,.02]):
                raise ArithmeticError('Admissible refined three-species state and exact event choice')
            late=rates(y);N,C,P,E=a.balances(y-a.seed())
            if max(abs(N+C+2*P),abs(N+P),abs(C+P),abs(E),abs(N-t['scalar_N']),
                   abs(late[0]-t['cold_rate_q003']),abs(late[1]-t['direct_cold_rate_q003']),
                   abs(late[2]-t['total_N_rate']))>2e-12:
                raise ArithmeticError('Independent endpoint check')
            a01,i01=read(path/f'{mode}-n{s}-i{s//2}.json.gz')
            j=3*s//4 if s==8000 else 7*s//8
            amid,imid=read(path/f'{mode}-n{s}-i{j}.json.gz')
            if any(v['identity']!=h or v['step']!=i or v['clocks']!=[u]
                   for v,i in ((a01,s//2),(amid,j))):
                raise ArithmeticError('Retain exact early and interior checkpoint identity')
            r1=rates(np.asarray(amid['state']))
            if max(abs(x-y) for x,y in zip(r1[:2],amid['cut_rates'],strict=True))>2e-14:
                raise ArithmeticError('Independent interior signed-rate witness')
            early=interval(z,v*np.asarray(a01['state'][:n]),.003)
            end=interval(z,v*y[:n],.003)
            rows.append(dict(steps=s,terminal_sha256=dig,early_raw_sha256=i01,interior_raw_sha256=imid,
                       interior_tGamma=j*.02/s,interior_projected_direct_total_rates=r1,
                       late_projected_direct_total_rates=late,closed_N=N,closed_over_same_held=N/o['clocks'][-1]['N'],
                       late_vs_G240_closed_N=N/b['rows'][-1]['closed']['scalar_N']-1,
                       archived_projected_cold_change=t['cold_N_q003']-u['cold_N_q003'],
                       early_late_support_intervals=[list(early),list(end)],
                       support_only_cold_change_interval=[end[0]-early[1],end[1]-early[0]]))
        out.append(dict(mode=mode,event_vector_sha256=signature(k),rows=rows))
    return dict(scope='Finite closed heavy-scalar .05 comparison, receiving and event changes separated, no continuum sign claim.',
                exact_reference_sha256=PIN,cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('path',type=Path);p.add_argument('refs',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
