"""Score the four closure choices at held windows, not just one selected tail."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit
from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_four_moment_input_sensitivity import FOUR, PIN, STOP
from timelike_portal_onsager_coverage_reference import mchi

EXPECTED=('d26831742f81d6b14a5e4f0be4fbbbf344043e063e84d36d21f41773e66a43c6','f95f8ff30348e8e14d2df1eea3814a4da784a35f908276df4aca6cfbb962d5d8','8def619fe24262f57c23268223c536c8f32c939c403b1cbe8693360033a1f773',FOUR,PIN)


def run(two,speed,pressure,four,prior):
    raw=[p.read_bytes() for p in (two,speed,pressure,four,prior)]
    if tuple(sha256(x).hexdigest() for x in raw)!=EXPECTED:
        raise ValueError('Use exact four comparator fits and their initial thermal archive')
    two,speed,pressure,four,prior=map(json.loads,raw)
    x0,_,_,ld,*_=prior['live'][-1];T=np.exp(ld-(STOP-x0))
    truth=np.asarray(four['measured_by_band'])
    c=truth.sum(axis=0)
    target=np.sum(abs(truth),axis=0)
    phases=[]
    for order in (152,224):
        z,w=quad(order);u=(1+z)*np.sqrt(120.)/2;q=u*u
        p=T*q;E=np.hypot(p,mchi);K=p*p/(E+mchi);P=p*p/(3*E);V=p*p/E**2
        W=np.exp(3*STOP)*2*T**3/np.pi**2*w*np.sqrt(120.)*u**5/evaluate(.9,0.,nodes=168)['n']
        y=np.stack((np.ones_like(p),K,P,V),axis=1)
        rho=K*K/(3*E*T);K=K/T
        shapes=[]
        t=two['rules'][-1]
        shapes.append(tuple(expit(t['eta_'+k]-E/t['T_'+k]) for k in ('before','after')))
        for r,Y,prefix in (
                (speed['rules'][-1],np.stack((np.ones_like(p),K,V),axis=1),'parameters_'),
                (pressure['rules'][-1],np.stack((np.ones_like(p),K,rho),axis=1),'pressure_fit_'),
                (four['rules'][-1],np.stack((np.ones_like(p),K,rho,V),axis=1),'')):
            shapes.append(tuple(expit(-Y@np.asarray(r[prefix+k])) for k in ('before','after')))
        results=[]
        for i,(a,b) in enumerate(shapes):
            fits=((y.T*(W*(b-a)))@windows(q)).T
            # N and K are constrained in all models; others only in branches below.
            js=([0,1],[0,1,3],[0,1,2],[0,1,2,3])[i]
            if max(abs((fits.sum(axis=0)-c)[js]))>2e-11:
                raise ArithmeticError('Published fit must still meet its own moment constraints')
            loss=(np.sum(abs(fits-truth),axis=0)/target).tolist()
            tails={str(k):(fits[j:,1].sum()/truth[j:,1].sum()) for j,k in ((3,4),(4,8),(5,16),(6,32))}
            results.append(dict(fit=('two','speed','pressure','four')[i],normalized_window_L1=loss,tail_kinetic_ratios=tails))
        phases.append(results)
    err=max(np.max(abs(np.array(a['normalized_window_L1'])-b['normalized_window_L1']))
            for a,b in zip(*phases,strict=True))
    if err>2e-8:
        raise ArithmeticError('Held violation scores resolved in two momentum rules')
    return dict(scope='Fixed set of soft windows on one prescribed source. No universal ranking.',
                input_sha256=list(EXPECTED),fields=['number','kinetic energy','pressure','speed-squared numerator'],
                normalized_window_L1_cross_rule_error=float(err),
                exact_soft_tail_kinetic={str(k):float(truth[j:,1].sum()) for j,k in ((3,4),(4,8),(5,16),(6,32))},
                results=phases[-1])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('two','speed','pressure','four','prior'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
