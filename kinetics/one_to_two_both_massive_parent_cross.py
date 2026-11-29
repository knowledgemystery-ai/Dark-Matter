"""Cross held and dynamic mother occupations at identical retained daughter states."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_both_massive_closed import DualMassClosed
from one_to_two_entropy_event_trial import pair_logits

DATE='2026-11-29'
HOLD='086632d423b42cb5f9f70b6466de938e02d199c0258db34a0cce8d85285b063b'
CLOSED='be6274e33188ca2b64ccd6bfd9433385ac64e88c70b51fb98a8ff020be6185b0'


def read(p,sha):
    b=p.read_bytes()
    if sha256(b).hexdigest()!=sha:raise ArithmeticError('Identical matched history')
    return json.loads(b)


def run(results):
    hh=read(results/f'one-to-two-both-massive-fixed-flow-{DATE}.json',HOLD)['cases']
    cc=read(results/f'one-to-two-both-massive-closed-{DATE}.json',CLOSED)['rows']
    out=[]
    for u,x,y in zip((.001,.05),hh,cc,strict=True):
        h=x['rows'][-1];c=y['cases'][-1];name=f'u{u}-n16000.json'
        b=read(results/f'both-massive-fixed-flow-{DATE}'/name,h['raw_sha256'])
        z=read(results/f'both-massive-closed-{DATE}'/name,c['raw_sha256'])
        a=DualMassClosed(u);k=a.k;n=k.nq
        held=np.asarray(b['terminal_state']);closed=np.asarray(z['state'])
        pp=[a.seed()[2*n:],closed[2*n:]]
        parent=[pair_logits(v,a.pi,a.pw,False)[0] for v in pp]
        cut=k.qphi<.003
        rows=[]
        for label,state in (('held',held),('closed',closed[:2*n])):
            B,_=pair_logits(state[:n],k.ip,k.wp,True)
            D,_=pair_logits(state[n:],k.ic,k.wc,False)
            net=[];gross=[]
            for p,A in zip(pp,parent,strict=True):
                r,g,st=a.event(np.r_[state,p])
                w=k.rateprefactor*(A*(1-D)+(A-D)*B)
                err=float(np.max(abs(r-w)/g))
                if err>3e-14 or st.any():raise ArithmeticError('Every event must close algebraically')
                net.append(r);gross.append(g)
            signed=k.rateprefactor*(parent[1]-parent[0])*(1-D+B)
            e=float(np.max(abs(net[1]-net[0]-signed)/(gross[0]+gross[1])))
            if e>3e-14:raise ArithmeticError('Exact affine mother intervention')
            rows.append(dict(daughters=label,bulk_rate_by_thermal_closed_mother=[float(sum(r)) for r in net],
                        cold_rate_by_thermal_closed_mother=[float(sum(r[cut])) for r in net],
                        affine_parent_effect_on_cold=float(sum(signed[cut])),affine_relative_residual=e))
        if max(abs(rows[0]['cold_rate_by_thermal_closed_mother'][0]-h['clocks'][-1]['direct_cold_rate_q003']),
               abs(rows[1]['cold_rate_by_thermal_closed_mother'][1]-c['rows'][-1]['closed']['direct_cold_rate_q003']))>5e-12:
            raise ArithmeticError('Both diagonal actual endpoints must reclose')
        out.append(dict(scalar_over_M=u,source_held_sha256=h['raw_sha256'],source_closed_sha256=c['raw_sha256'],cases=rows))
    return dict(scope='Instantaneous parent swap on frozen daughter endpoints; not four finite histories or an actual external reset.',
                cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
