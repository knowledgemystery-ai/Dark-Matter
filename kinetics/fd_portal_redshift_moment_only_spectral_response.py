"""Ask whether a two-moment FD fit preserves the distribution of a known perturbation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import root
from scipy.special import expit

from fd_number_heat_state_reference import evaluate,quad
from fd_portal_redshift_first_order_pair_source import PIN, windows
from timelike_portal_onsager_coverage_reference import mchi

PERTURB='9784a54b9ae123f8478dad327fedf5880c90487a3e6d44ca66868615daa46e61'


def run(perturb,original):
    if sha256(perturb.read_bytes()).hexdigest()!=PERTURB or sha256(original.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Need exact first-order shape correction and its initial archive')
    d=json.loads(perturb.read_bytes())
    x0,_,e0,l0,*_=json.loads(original.read_bytes())['live'][-1]
    x1=d['clock'][1]
    if x0!=d['clock'][0]:
        raise ArithmeticError('No clock interpolation allowed')
    shift=x1-x0
    D0=np.exp(l0)
    base=np.asarray(d['base_number_and_endpoint_kinetic'])
    delta=np.asarray(d['total_projected_per_original_count'])[:,:2]
    y0=base.sum(axis=0)
    y1=(base+delta).sum(axis=0)
    n0=evaluate(.9,0.,nodes=168)['n']
    out=[]
    for n in (152,224):
        g,w=quad(n)
        t=(1+g)*np.sqrt(120.)/2
        q=t*t
        reduced=D0*np.exp(-shift)
        p=reduced*q
        E=np.hypot(p,mchi)
        K=p*p/(E+mchi)
        W=np.exp(3*x1)*2*reduced**3/np.pi**2*w*np.sqrt(120.)*t*q*q/n0
        P=np.stack((W,W*K))
        windows_here=windows(q)

        def f(u):
            e,l=u
            a=E*np.exp(-l)
            f0=expit(e-a)
            h=f0*expit(a-e)
            return f0,np.stack((h,h*a),axis=1)

        def fit(target,seed):
            ans=root(lambda u:P@f(u)[0]/target-1.,seed,
                     jac=lambda u:(P@f(u)[1])/target[:,None],tol=2e-12)
            rr=np.max(abs(P@f(ans.x)[0]/target-1.))
            if rr>2e-12:
                raise ArithmeticError('Fermion FD fit must preserve changed moment totals')
            return ans.x,float(rr)

        u,er0=fit(y0,[e0+mchi*(1./reduced-1./D0),np.log(reduced)])
        v,er1=fit(y1,u)
        x=(P*(f(v)[0]-f(u)[0]))@windows_here
        fit_delta=x.T
        diff=delta-fit_delta
        jacobian=f(u)[1]
        linear_step=np.linalg.solve(P@jacobian,y1-y0)
        lin_delta=((P*(jacobian@linear_step))@windows_here).T
        linear_defect=np.max(abs(lin_delta-fit_delta),axis=0)
        if np.max(abs((lin_delta-fit_delta).sum(axis=0)))>2e-11:
            raise ArithmeticError('Linearized moment fit must share both moment increments')
        if np.max(abs(diff.sum(axis=0)))>2e-11:
            raise ArithmeticError('Redistribution mismatch cannot change either fitted moment')
        out.append(dict(order=n,eta_before=float(u[0]),eta_after=float(v[0]),T_before=float(np.exp(u[1])),
                        T_after=float(np.exp(v[1])),fit_residuals=[er0,er1],
                        refitted_change=fit_delta.tolist(),linearized_fd_fit_change=lin_delta.tolist(),
                        linear_vs_exact_fd_fit_difference=linear_defect.tolist(),exact_minus_refitted=diff.tolist()))
    err=float(np.max(abs(np.array(out[-1]['refitted_change'])-out[0]['refitted_change'])))
    if err>2e-9:
        raise ArithmeticError('Independent rules failed to resolve the FD moment response')
    r=np.array(out[-1]['refitted_change'])
    return dict(scope='Moment-only FD response to a prescribed first-order collision correction, not a dynamical thermalization model.',
                paired_perturbation_sha256=PERTURB,prior_sha256=PIN,clock=d['clock'],
                moment_fields=['number','endpoint kinetic energy'],same_moment_totals_before=y0.tolist(),
                same_moment_totals_after=y1.tolist(),prescribed_first_order_change=delta.tolist(),rules=out,
                exact_tail_q8_kinetic_change=float(delta[4:,1].sum()),
                fd_fit_tail_q8_kinetic_change=float(r[4:,1].sum()),
                phase_space_rule_max_difference=err)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('perturb',type=Path)
    p.add_argument('original',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
