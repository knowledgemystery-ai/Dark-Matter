"""Independently isolate the received-bin covariance behind the discrete energy defect."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_partial_burst_control import daughter_seed, kernel
from one_to_two_partial_burst_receipt import load_case, terminal_energy

SUMMARY='38834ca2ac1e126eb895c4eaca38d8e9fb7332e422daf47c26d97301b0632520'


def independent(k,y,bose):
    a=k.parent_fermi
    p=y[:k.nq];c=y[k.nq:]
    xv=p[k.ip]; x=p[k.ip+1]
    yv=c[k.ic]; z=c[k.ic+1]
    wp=k.wp; wc=k.wc
    mp=xv+wp*(x-xv);mc=yv+wc*(z-yv)
    cvp=wp*(1-wp)*(k.avg_q[k.ip+1]-k.avg_q[k.ip])*(x-xv)
    cvc=wc*(1-wc)*(k.avg_q[k.ic+1]-k.avg_q[k.ic])*(z-yv)
    if bose:
        sp=(a-mc)*cvp
        sc=-(a+mp)*cvc
    else:
        sp=-(1-a)*mc*cvp
        sc=-(a+(1-a)*mp)*cvc
    rate=k.rateprefactor
    return float(np.dot(rate,sp)),float(np.dot(rate,sc))


def run(root,receipt):
    rb=receipt.read_bytes()
    b=gzip.decompress(rb) if receipt.suffix=='.gz' else rb
    if sha256(b).hexdigest()!=SUMMARY:
        raise ArithmeticError('Use the untouched seeded benchmark reduction')
    data=json.loads(b)
    out=[]
    for g in range(3):
        k=kernel(g)
        for j,p in enumerate(data['projections']):
            n,raw,d=load_case(root,g,j,False,True)
            if data['complete_raw_case_sha256'][n.removesuffix('.gz')]!=d:
                raise ArithmeticError('Archive must exactly match previously accepted input')
            s=[]
            for case,r in zip(raw['cases'],p['terminal_energy_by_grid'][g],strict=True):
                y=np.r_[case['terminal_bose_occupation'],case['terminal_daughter_occupation']]
                h=terminal_energy(k,case)
                if h!=r: raise ArithmeticError('Archived deposited and event rates changed')
                f,c=independent(k,y,case['stimulated'])
                off=abs(f+c-h['measured_deposition_minus_event_rate'])
                scale=max(abs(f)+abs(c),1e-100)
                if off>2e-10*scale:
                    raise ArithmeticError('Independent covariance attribution failed')
                y0=np.r_[np.zeros(k.nq),daughter_seed(k,p['xi'])]
                g0=independent(k,y0,case['stimulated'])
                if g0[0]!=0 or (g0[1]>0)!=(p['xi']>0):
                    raise ArithmeticError('Expected exclusively daughter decreasing-occupation initial covariance')
                s.append(dict(stimulated=case['stimulated'],initial_covariance=list(g0),
                              terminal_scalar_and_fermion_covariance=[f,c],
                              terminal_sum=f+c,terminal_independent_relative_error=off/scale))
            out.append(dict(grid_index=g,xi=p['xi'],cases=s))
    return dict(scope='Rate-weighted deposition covariance, finite stock operator. Not a correction or integrated energy claim.',
                raw_reference_sha256=SUMMARY,original_moment_covariances=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','receipt'):p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
