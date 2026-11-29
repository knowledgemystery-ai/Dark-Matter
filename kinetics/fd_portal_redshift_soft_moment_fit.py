"""Compare exact and softened extra constraints with known synthetic measurement stresses."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit
from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_four_moment_input_sensitivity import FOUR,PIN,STOP
from timelike_portal_onsager_coverage_reference import mchi

STRENGTHS=(0.,.1,.3,1.,3.,10.)
ERRORS=((0.,0.),(-.01,-.01),(-.01,.01),(.01,-.01),(.01,.01))


def run(four,prior):
    raw=[p.read_bytes() for p in (four,prior)]
    if [sha256(x).hexdigest() for x in raw]!=[FOUR,PIN]:
        raise ValueError('Use the exact four-moment shape and initial chart')
    r,s=map(json.loads,raw)
    x0,_,_,ld,*_=s['live'][-1]
    scale=np.exp(ld-(STOP-x0))
    box=np.asarray(r['measured_by_band'])
    d=box.sum(axis=0); D=d/np.array([1.,scale,scale,1.])
    T=box[4:,1].sum()
    if min(D)<=0 or T<=0:
        raise ArithmeticError('Relative stress requires positive increments')
    c0=np.array(r['rules'][-1]['before'])
    # Change from [1,K/T,(2K/3-P)/T,v²] to [1,K/T,P/T,v²].
    c0=np.array([c0[0],c0[1]+2*c0[2]/3,-c0[2],c0[3]])
    snaps=[]
    for n in (152,224):
        a,w=quad(n);z=(1+a)*np.sqrt(120.)/2;q=z*z
        p=scale*q;E=np.hypot(p,mchi);K=p*p/(E+mchi);P=p*p/(3*E);V=p*p/E**2
        Y=np.stack((np.ones_like(p),K/scale,P/scale,V),axis=1)
        W=np.exp(3*STOP)*2*scale**3/np.pi**2*w*np.sqrt(120.)*z**5/evaluate(.9,0.,nodes=168)['n']
        tail=K*windows(q)[:,4:].sum(axis=1)
        fs=expit(-Y@c0);M0=Y.T@(W*fs)
        G=(Y.T*(W*fs*(1-fs)))@Y
        H=G[2:,2:]-G[2:,:2]@np.linalg.solve(G[:2,:2],G[:2,2:])
        k,E0=np.linalg.eigh(H/np.outer(D[2:],D[2:]))
        if min(k)<=0:
            raise ArithmeticError('Need two resolved conditional directions')
        R=np.r_[0.,0.,k[0]*D[2:]**2]
        records=[]
        for strength in STRENGTHS:
            Q=strength*R
            Lam,U=np.linalg.eigh(G+np.diag(Q)); B=(U/np.sqrt(Lam))@U.T
            AB=Y@B
            cases=[]
            for pe,ve in ERRORS:
                measured=D*(1+np.array([0.,0.,pe,ve]))
                goal=(M0+measured)@B
                def fit(u):
                    z=expit(-Y@c0-AB@u)
                    C=B@u
                    return AB.T@(W*z)-(Q*C)@B-goal
                def jac(u):
                    z=expit(-Y@c0-AB@u)
                    return -(AB.T*(W*z*(1-z)))@AB-(B.T*Q)@B
                u=root(fit,np.zeros(4),jac=jac,tol=2e-12).x
                c=c0+B@u
                if np.max(abs(fit(u)))>2e-11 or c[1]+c[2]/3<=0.:
                    raise ArithmeticError('Soft solution must be resolved and UV normalizable')
                diff=expit(-Y@c)-fs
                physical=Y.T@(W*diff)
                if max(abs(physical[:2]-D[:2]))>2e-11:
                    raise ArithmeticError('Hard number and kinetic increments must remain exact')
                cases.append(dict(pressure_error=pe,speed_error=ve,tail_over_direct=float(W@(diff*tail)/T),
                                  soft_relative_offset=((physical[2:]-measured[2:])/D[2:]).tolist()))
            values=[c['tail_over_direct'] for c in cases]
            records.append(dict(strength=strength,nominal=values[0],box_corners=[min(values[1:]),max(values[1:])],
                                worst_tested_absolute_error=max(abs(v-1.) for v in values),samples=cases))
        snaps.append(dict(order=n,normalized_conditional_gram_eigenvalues=k.tolist(),weak_direction=E0[:,0].tolist(),records=records))
    a,b=snaps
    err=max(abs(c['tail_over_direct']-d['tail_over_direct']) for e,f in zip(a['records'],b['records'],strict=True)
            for c,d in zip(e['samples'],f['samples'],strict=True))
    if err>2e-8:
        raise ArithmeticError('Held softness response should be resolved across quadratures')
    return dict(scope='Hypothetical errors in two small increments with exact number and kinetic energy; no measured covariance.',
                input_sha256=[FOUR,PIN],choice='Strength one uses the weakest nominal conditional direction, not a held-tail target.',
                rule_tail_ratio_maximum_difference=float(err),rules=snaps)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('four',type=Path);p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
