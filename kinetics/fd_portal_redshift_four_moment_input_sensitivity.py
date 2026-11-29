"""Quantify exact-closure response to a controlled error in the pressure increment."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate, quad
from fd_portal_redshift_first_order_pair_source import PIN,windows
from timelike_portal_onsager_coverage_reference import mchi

FOUR='6d9a9d788547fa33e56126a020da59aa386aa567d4031e8398abfc58e7babbb9'
STOP=5.041088894253462


def run(four,prior):
    raw=[p.read_bytes() for p in (four,prior)]
    if [sha256(s).hexdigest() for s in raw]!=[FOUR,PIN]:
        raise ValueError('Use exact four-moment fit and matching cooling reference')
    data,start=map(json.loads,raw)
    x0,_,_,ld,*_=start['live'][-1]
    scale=np.exp(ld-(STOP-x0))
    s=data['rules'][-1]
    c0,c1=map(np.asarray,(s['before'],s['after']))
    inc=np.array(data['measured_by_band']).sum(axis=0)
    observed_tail=np.array(data['measured_by_band'])[4:,1].sum()
    if inc[2]<=0. or observed_tail<=0.:
        raise ArithmeticError('Perturb a nonzero measured pressure increment')
    out=[]
    for order in (152,224):
        g,w=quad(order);u=(1+g)*np.sqrt(120.)/2; q=u*u
        p=scale*q; E=np.hypot(p,mchi);K=p*p/(E+mchi);P=p*p/(3*E);V=p*p/E**2
        W=np.exp(3*STOP)*2*scale**3/np.pi**2*w*np.sqrt(120.)*u**5/evaluate(.9,0.,nodes=168)['n']
        Y=np.stack((np.ones_like(p),K/scale,K*K/(3*E*scale),V),axis=1)
        Q=np.stack((np.ones_like(p),K,P,V),axis=1)
        tail=K*windows(q)[:,4:].sum(axis=1)
        f=lambda c:expit(-Y@c)
        f0=f(c0);f1=f(c1)
        old=float(W@((f1-f0)*tail))
        G=(Y.T*(W*f1*(1-f1)))@Y
        L,U=np.linalg.eigh(G); B=(U/np.sqrt(L))@U.T
        V0=Y@B
        # Analytical derivative with respect to pressure-increment relative error.
        e=np.array([0.,0.,-inc[2]/scale,0.])
        slope=float((W*f1*(1-f1)*tail)@Y@(np.linalg.solve(G,e)))
        endpoints=[]
        for rel in (-.01,-.001,0.,.001,.01):
            target=V0.T@(W*f1)+rel*(e@B)
            def hit(t):
                a=expit(-Y@c1-V0@t)
                return V0.T@(W*a)-target
            def j(t):
                a=expit(-Y@c1-V0@t)
                return -(V0.T*(W*a*(1-a)))@V0
            ans=root(hit,np.zeros(4),jac=j,tol=2e-12)
            c=c1+B@ans.x
            y=f(c)
            vals=Q.T@(W*(y-f0))
            if max(abs(hit(ans.x)))>2e-11 or max(abs(vals-(inc+np.array([0.,0.,inc[2]*rel,0.]))))>2e-11 or c[1]+c[2]/3<=0.:
                raise ArithmeticError('Need perturbed pressure and other physical moments accurately fixed')
            endpoints.append(dict(relative_pressure_increment_error=rel,tail_over_direct=float(W@((y-f0)*tail)/observed_tail)))
        fd=(endpoints[3]['tail_over_direct']-endpoints[1]['tail_over_direct'])/.002
        exponent=slope/observed_tail
        if abs(fd-exponent)>2e-5*max(abs(exponent),1.):
            raise ArithmeticError('Implicit derivative and independently perturbed fits disagree')
        out.append(dict(order=order,nominal_tail_ratio=old/observed_tail,relative_pressure_error_slope_of_tail_ratio=exponent,
                        local_central_difference=fd,cases=endpoints))
    err=max(abs(a['tail_over_direct']-b['tail_over_direct']) for a,b in zip(out[0]['cases'],out[1]['cases'],strict=True))
    if err>2e-8:
        raise ArithmeticError('Resolved pressure sensitivity on both quadratures')
    return dict(scope='Controlled measurement perturbation in the four-moment ansatz, not observational error.',
                input_sha256=[FOUR,PIN],clock=[x0,STOP],fixed_other_moments=['number','kinetic energy','speed-squared numerator'],
                exact_endpoint_tail_kinetic_increment=float(observed_tail),maximum_rule_difference=err,rules=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('four',type=Path);p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
