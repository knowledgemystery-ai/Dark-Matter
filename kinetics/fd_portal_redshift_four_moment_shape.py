"""Check four-moment closure against independent held momentum windows."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate, quad
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_mixed_pressure_speed import INPUTS, SPEED
from timelike_portal_onsager_coverage_reference import mchi


def run(pair, elastic, speed_pair, speed_elastic, prior):
    raw=[p.read_bytes() for p in (pair,elastic,speed_pair,speed_elastic,prior)]
    ids=INPUTS[:2]+SPEED+(INPUTS[-1],)
    if tuple(sha256(a).hexdigest() for a in raw)!=ids:
        raise ValueError('Need exact matched pressure and speed projection receipts')
    pp,ep,pv,ev,pr=map(json.loads,raw)
    x0,_,_,ld,*_=pr['live'][-1]
    x=pp['end_x']; scale=np.exp(ld-(x-x0))
    def delta(a,b):
        r=np.asarray(a['rates_per_original_dark_count'])
        return (r[0]-r[1]+np.asarray(b['spectrum_net_per_original_count']))[:,(0,1,3)]
    A=delta(pp,ep); B=delta(pv,ev)
    if np.max(abs(A[:,:2]-B[:,:2]))>2e-12:
        raise ArithmeticError('Held projections must describe the same prescribed source')
    change=np.column_stack((A,B[:,2]))
    base=np.column_stack((pp['unchanged_background'],np.asarray(pv['unchanged_background'])[:,2]))
    n0=evaluate(.9,0.,nodes=168)['n']
    results=[]
    for order in (152,224):
        g,w=quad(order);u=(1+g)*np.sqrt(120.)/2;q=u*u
        p=scale*q;E=np.hypot(p,mchi);K=p*p/(E+mchi);P=p*p/(3*E);V=p*p/E**2
        M=np.exp(3*x)*2*scale**3/np.pi**2*w*np.sqrt(120.)*u**5/n0
        Y=np.stack((np.ones_like(p),K/scale,K*K/(3*E*scale),V),axis=1)
        Q=np.stack((np.ones_like(p),K,P,V),axis=1)
        z=np.array([.89,.97,0.,2.12])
        f=expit(-Y@z); G=(Y.T*(M*f*(1-f)))@Y
        L,Vect=np.linalg.eigh(G)
        if min(L)<=0.:
            raise ArithmeticError('Moment Gram matrix must have four resolved positive directions')
        B0=(Vect/np.sqrt(L))@Vect.T
        M0=Y@B0
        norm0=np.linalg.cond((M0.T*(M*f*(1-f)))@M0)
        def fit(data):
            n,k,p,v=data.sum(axis=0)
            target=np.array([n,k/scale,(2*k/3-p)/scale,v])@B0
            def residual(t):
                F=expit(-Y@z-M0@t)
                return M0.T@(M*F)-target
            def jac(t):
                F=expit(-Y@z-M0@t)
                return -(M0.T*(M*F*(1-F)))@M0
            r=root(residual,np.zeros(4),jac=jac,tol=2e-12)
            c=z+B0@r.x
            if max(abs(residual(r.x)))>2e-11 or c[1]+c[2]/3<=0.:
                raise ArithmeticError('Four-moment fit must remain resolved and UV normalizable')
            return expit(-Y@c),c
        a,c0=fit(base);b,c1=fit(base+change)
        pred=((Q.T*(M*(b-a)))@windows(q)).T
        err=float(max(abs((pred-change).sum(axis=0))))
        if err>2e-11:
            raise ArithmeticError('All four physical increments must match')
        results.append(dict(order=order,initial_basis_condition=float(L[-1]/L[0]),
                            orthogonalized_condition=float(norm0),before=c0.tolist(),after=c1.tolist(),
                            predicted_by_band=pred.tolist(),constraint_error=err))
    A,B=(np.array(v['predicted_by_band']) for v in results)
    err=float(np.max(abs(A-B)))
    if err>2e-9:
        raise ArithmeticError('Independent quadrature for held windows')
    return dict(scope='Four-moment positive shape ansatz on the prescribed first-order correction, not dynamics.',
                input_sha256=list(ids),fields=['number','kinetic energy','pressure','count-weighted squared speed'],
                measured_by_band=change.tolist(),rules=results,independent_rule_error=err,
                recovered_q8_tail_ratio=float(B[4:,1].sum()/change[4:,1].sum()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('pair','elastic','speed_pair','speed_elastic','prior'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
