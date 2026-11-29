"""Re-evaluate the exact closed endpoint with only the parent restored."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import pair_logits
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed
from one_to_two_q_first_receiving_flow_receipt import rd

D='2026-11-29'
REF='148cdfe4d4ce86338812da720d138c2bd078a4b0bef7622e3700acb86d677b13'


def run(results):
    a=Closed(build(2),216);k=a.k;n=a.n
    old,_=rd(results/f'one-to-two-q-first-live-parent-flow-{D}.json',REF)
    rows=[]
    for trial in old['cases']:
        s=trial['steps']
        z,h=rd(results/f'q-first-live-parent-{D}/live-216-n{s}.json.gz',trial['raw_sha256'])
        y=np.asarray(z['terminal_state'])
        if y.shape!=(576,) or z['identity']['steps']!=s or min(y)<0 or max(y[n:])>1:
            raise ArithmeticError('Use the original admitted closed trajectory')
        r,g,blocked=a.event(y)
        seed=a.seed();recovered=np.r_[y[:2*n],seed[2*n:]]
        v,w,b0=a.event(recovered)
        if blocked.any() or b0.any():
            raise ArithmeticError('Both closed endpoints admit unambiguous log odds')
        p,_=pair_logits(y[2*n:],a.pi,a.pw,False)
        f,_=pair_logits(seed[2*n:],a.pi,a.pw,False)
        b,_=pair_logits(y[:n],k.ip,k.wp,True)
        c,_=pair_logits(y[n:2*n],k.ic,k.wc,False)
        delta=k.rateprefactor*(1+b-c)*(p-f)
        err=float(np.max(abs(r-v-delta)/np.maximum(g+w,1e-100)))
        fd=float(np.max(abs(v-k.event(y[:2*n])[0])/np.maximum(w,1e-100)))
        if max(err,fd)>2e-14:
            raise ArithmeticError('Same-parent held reduction and local switch independently reclose')
        cold=k.qphi<.003
        cr=float(r[cold].sum());cv=float(v[cold].sum())
        rn=float(r.sum());vn=float(v.sum())
        if not 0<cr<cv or not 0<rn<vn:
            raise ArithmeticError('Expect positive but diminished closed slopes on the archived state')
        rows.append(dict(steps=s,raw_sha256=h,live_total=rn,parent_restored_total=vn,live_cold=cr,parent_restored_cold=cv,
                        actual_over_restored_total=rn/vn,actual_over_restored_cold=cr/cv,
                        signed_change_share_from_direct_cold=float(delta[cold].sum()/delta.sum()),
                        independent_differential_residual=err,held_operator_match=fd))
    return dict(scope='Instantaneous closed endpoint parent swap; holding daughters fixed does not predict an entire different trajectory.',
                exact_closed_lifecycle_receipt=REF,cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
