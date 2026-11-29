"""Replay the final finite window's gross sources on an exact collision-off chart."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_final_window_gross_number import PIN, EOS
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel


def run(eos, prior):
    raw=prior.read_bytes()
    if sha256(raw).hexdigest()!=PIN or sha256(eos.read_bytes()).hexdigest()!=EOS:
        raise ValueError('Exact final-window restart and EOS required')
    x0,*y=json.loads(raw)['live'][-1]
    start=np.asarray(y[:3])
    sm=StandardModel(eos)
    dx=np.log(sm.state(start[0])[2]/sm.state(.0107)[2])/3.
    a=np.linspace(0.,dx,17)
    n0=evaluate(.9,0.,nodes=168)['n']
    all_rules=[]
    for o,order,n in (((13,36,26),4,112),((17,44,32),8,168)):
        s=CombinedExpansion(sm,PositivePortal(o),n)
        nodes,w=leggauss(order)
        Q=np.zeros(4)
        for left,right in zip(a[:-1],a[1:],strict=True):
            h=(right-left)/2
            z=[]
            for d in (right+left)/2+h*nodes:
                T,e,b=s.drift_chart(start,d)
                D=np.exp(b)
                K=hubble(sm.state(T)[0],s.bath((e,b))['rho'])
                f=s.p.moments(T,D,e)
                net=np.array([f[3],f[3]+f[0],f[4],f[4]+f[1]])
                if min(net)<=0:
                    raise ArithmeticError('Every gross side must be strictly positive')
                z.append(np.exp(3*(x0+d))*net*np.array([2.,2.,1.,1.])/(n0*K))
            Q+=h*(w@np.asarray(z))
        all_rules.append(Q)
    err=abs(all_rules[1]-all_rules[0])
    if max(err)>2e-8:
        raise ArithmeticError('Passive integral resolution failed')
    return dict(scope='Exact collision-off thermodynamic path; gross currents are diagnostics only.',
                prior_sha256=PIN,eos_sha256=EOS,x_start=x0,x_stop=x0+dx,
                columns=['positive_number','inverse_number','positive_timelike_energy','inverse_timelike_energy'],
                normalization='Every moment divided by original dark count, so energy columns give GeV per original count.',
                integrated=all_rules[-1].tolist(),independent_difference=err.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
