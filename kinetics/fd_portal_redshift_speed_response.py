"""Compare the endpoint mean squared-speed increment with the FD moment refit."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit
from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_first_order_pair_source import PIN
from timelike_portal_onsager_coverage_reference import mchi

INPUTS=('cb755d504ed453b5693068e30572ae3015c9736c336a0d33636d9fe74fe92058','c4b07b87abe29d0bdde587d27b7286c31d9afacf1efa6a72777c6ff049f813cd','d26831742f81d6b14a5e4f0be4fbbbf344043e063e84d36d21f41773e66a43c6',PIN)


def run(pair,elastic,refit,prior):
    raw=[p.read_bytes() for p in (pair,elastic,refit,prior)]
    if tuple(sha256(b).hexdigest() for b in raw)!=INPUTS:
        raise ValueError('Exact speed projections and moment-matched reference required')
    a,b,c,d=map(json.loads,raw)
    x0,_,_,ld0,*_=d['live'][-1]
    x=c['clock'][-1]
    if x0!=a['start_x'] or x!=a['end_x'] or x!=b['end_x']:
        raise ArithmeticError('Inconsistent redshift clocks')
    base=np.asarray(a['unchanged_background'])
    g=np.asarray(a['rates_per_original_dark_count'])
    el=np.asarray(b['spectrum_net_per_original_count'])
    net=(g[0]-g[1]+el).sum(axis=0)
    N,V=base.sum(axis=0)[[0,2]]
    delta_n,delta_v=net[[0,3]]
    actual=(V+delta_v)/(N+delta_n)-V/N
    calc=[]
    for n in (152,224):
        z,w=quad(n)
        u=(1+z)*np.sqrt(120.)/2
        v=np.exp(ld0-(x-x0))
        q=v*u*u
        E=np.hypot(mchi,q)
        M=np.exp(3*x)*2*v**3/np.pi**2*w*np.sqrt(120.)*u**5/evaluate(.9,0.,nodes=168)['n']
        def moment(key):
            r=c['rules'][-1]
            f=expit(r['eta_'+key]-E/r['T_'+key])
            return np.array([M@f,M@(f*q*q/(E*E)),M@(f*q*q/(E+mchi))])
        f0=moment('before')
        f1=moment('after')
        if max(abs((f1-f0)[[0,2]]-net[[0,1]]))>2e-11:
            raise ArithmeticError('FD fit must match number and kinetic increments')
        calc.append(float(f1[1]/f1[0]-f0[1]/f0[0]))
    if abs(calc[1]-calc[0])>1e-11:
        raise ArithmeticError('Independent momentum rules do not resolve the speed response')
    return dict(scope='A finite first-order squared-speed moment; not a transport or structure-formation observable.',
                exact_inputs=list(INPUTS),clock=[x0,x],background_mean_speed_squared=float(V/N),
                direct_mean_speed_squared_increment=float(actual),fd_refit_mean_speed_squared_increments=calc,
                fd_over_direct_increment=float(calc[-1]/actual),elastic_numerator_increment=float(el[:,3].sum()),
                signed_count_increment=float(delta_n),speed_squared_numerator_increment=float(delta_v))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('pair','elastic','refit','prior'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
