"""Compare fifth kinetic-window constraints on a fixed archived perturbation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit
from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_four_moment_input_sensitivity import FOUR,PIN,STOP
from timelike_portal_onsager_coverage_reference import mchi

CUTS=np.array([4.,8.,16.,32.,64.])


def run(four,prior):
    raw=[p.read_bytes() for p in (four,prior)]
    if [sha256(x).hexdigest() for x in raw]!=[FOUR,PIN]:
        raise ValueError('Use exact four-moment and endpoint receipts')
    d,start=map(json.loads,raw)
    x0,_,_,ld,*_=start['live'][-1]
    scale=np.exp(ld-(STOP-x0))
    change=np.asarray(d['measured_by_band'])
    true=np.array([change[j:,1].sum() for j in (3,4,5,6)])
    c0,c1=map(np.asarray,(d['rules'][-1]['before'],d['rules'][-1]['after']))
    actual=change.sum(axis=0)
    if min(true)<=0.:
        raise ArithmeticError('Positive compared direct tail increments')
    rows=[]
    for order in (160,224,300):
        z,w=quad(order);u=(1+z)*np.sqrt(120.)/2;q=u*u
        p=scale*q;E=np.hypot(p,mchi);K=p*p/(E+mchi);P=p*p/(3*E);V=p*p/E**2
        W=np.exp(3*STOP)*2*scale**3/np.pi**2*w*np.sqrt(120.)*u**5/evaluate(.9,0.,nodes=168)['n']
        Y=np.stack((np.ones_like(p),K/scale,K*K/(3*E*scale),V),axis=1)
        Q=np.stack((np.ones_like(p),K,P,V),axis=1)
        T=K[:,None]*expit(np.log(q[:,None]/CUTS)/.18)
        before,after=(expit(-Y@c) for c in (c0,c1))
        if max(abs(Q.T@(W*(after-before))-actual))>2e-11:
            raise ArithmeticError('Archived before/after fits must match all four physical increments')
        base=T.T@(W*(after-before))
        h=np.sqrt(W*after*(1-after)); U,s,R=np.linalg.svd(h[:,None]*Y,full_matrices=False)
        if min(s)<=0.:
            raise ArithmeticError('Resolved four-moment span required')
        G=h[:,None]*T[:,:4]/scale
        residue=G-U@(U.T@G)
        v=np.linalg.norm(residue,axis=0)
        if min(v)<=0.:
            raise ArithmeticError('Fifth window must be independent')
        orth=(residue/v).T@(residue/v)
        fits=[]
        for j,cut in enumerate(CUTS[:4]):
            A=np.column_stack((Y,T[:,j]/scale))
            _,l,p=np.linalg.svd(h[:,None]*A,full_matrices=False)
            if min(l)<=0.:
                raise ArithmeticError('Resolved fifth direction required')
            B=p.T/l
            H=A@B
            start_target=H.T@(W*after)
            change_target=(true[j]-base[j])*B[-1,:]/scale
            u=np.zeros(5)
            for step in range(1,129):
                target=start_target+(step/128)*change_target
                def residual(v):
                    z=expit(-Y@c1-H@v)
                    return H.T@(W*z)-target
                def jac(v):
                    z=expit(-Y@c1-H@v)
                    return -(H.T*(W*z*(1-z)))@H
                u=root(residual,u,jac=jac,tol=2e-12).x
                if max(abs(residual(u)))>2e-11:
                    raise ArithmeticError('Fifth-window continuation failed to converge')
            total=np.r_[c1,0.]+B@u
            f=expit(-A@total)
            diff=f-before
            values=T.T@(W*diff)
            slope=total[1]+total[2]/3+total[4]
            if abs(values[j]/true[j]-1.)>5e-9 or max(abs(Q.T@(W*diff)-actual))>2e-11 or slope<=0.:
                raise ArithmeticError('Four core moments and one measured window must all match, with decaying UV')
            fits.append(dict(fitted_cut=float(cut),tail_ratios=(values[:4]/true).tolist(),coefficients=total.tolist(),
                             asymptotic_slope_per_q=float(slope),q64_over_four=float(values[4]/base[4])))
        rows.append(dict(order=order,four_ratios=(base[:4]/true).tolist(),four_slope=float(c1[1]+c1[2]/3),
                         residual_norm_fraction=(v*v/np.sum(G*G,axis=0)).tolist(),residual_overlap=orth.tolist(),fits=fits))
    err=max(abs(np.array(row['fits'][j]['tail_ratios'])-np.array(rows[-1]['fits'][j]['tail_ratios'])).max()
            for row in rows[:-1] for j in range(4))
    if err>2e-8:
        raise ArithmeticError('Held tail transfer must be resolved across quadratures')
    return dict(scope='Additional constraints on one archived synthetic perturbation, not universal prediction.',
                exact_inputs=[FOUR,PIN],soft_lower_cuts=CUTS[:4].tolist(),direct_increments=true.tolist(),
                maximum_ratio_rule_difference=float(err),rules=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('four',type=Path);p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
