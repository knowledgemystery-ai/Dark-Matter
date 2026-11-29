"""Audit signed cold rates on both independently admitted massive endpoints."""
import argparse
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_donor_event_stage import M, Trial
from one_to_two_q_first_receiving_flow_receipt import rd

D='2026-11-29'
REF={50:'4e5a69062d0f33bbeac7288e4f203952e56efd13ea3b1c828169601824bf3547',
     90:'05082329ee1e366934c50fcedc4083487166c6a3a7d31a646644e69cdf720df8'}


def run(results):
    cases=[]
    for m,sha in REF.items():
        u,_=rd(results/f'one-to-two-massive-donor-{m}-fixed-flow-{D}.json',sha)
        k=Trial(M*(m/100));n=k.nq
        for tr in u['cases']:
            s=tr['steps']
            x,h=rd(results/f'massive-donor-{m}-{D}/mass{m}-n{s}.json.gz',tr['raw_sha256'])
            a,b=tr['comparison'];y=np.asarray(x['terminal_state'])
            z,g,c=k.event(y);ds=k.expand(z)*np.r_[k.phi_volume,k.chi_volume]
            if c.any() or abs(ds[:n].sum()-z.sum())>4e-15*g.sum():
                raise ArithmeticError('Signed event and projection ledgers diverged')
            lo,hi=k.edges[:-1],k.edges[1:]
            cut=.003
            x=np.maximum(np.minimum(hi,cut)**3-lo**3,0)/(hi**3-lo**3)
            nc=float(np.dot(ds[:n],x))
            total=float(ds[:n].sum())
            early=a['cold_q003']*a['N_generated'];late=b['cold_q003']*b['N_generated']
            direct=float(z[k.qphi<cut].sum())
            if min(a['N_generated'],b['N_generated'])<=0 or (nc*direct)<=0:
                raise ArithmeticError('Projected and direct cold derivative signs must agree in the archived fixture')
            cases.append(dict(mass_label=m,steps=s,raw_sha256=h,exact_number_receipt=sha,
                early_cold_number=early,late_cold_number=late,cold_number_relative_interval_change=late/early-1.,
                late_total_rate=total,late_cold_projected_rate=nc,late_cold_direct_rate=direct))
    return dict(scope='Matched finite endpoints and instantaneous signed rates; not location of a maximum, time convergence beyond samples or cosmology.',cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
