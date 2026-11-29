"""Construct distinct Pauli-admissible endpoint shapes with the same three moments."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.optimize import linprog

from fd_number_heat_state_reference import evaluate,quad
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshifted_shape_vs_fd import PIN,phase
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi

EPSILON=.2


def run(eos,prior,target=.0107):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(prior.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Exact lower-temperature restart and EOS required')
    x0,T,e,l,*_=json.loads(prior.read_bytes())['live'][-1]
    D0=np.exp(l)
    sm=StandardModel(eos)
    if not .010<=target<=T:
        raise ValueError('Target must be within the finite cooling interval')
    span=np.log(sm.state(T)[2]/sm.state(target)[2])/3.
    scale=D0*np.exp(-span)
    now=target
    n0=evaluate(.9,0.,nodes=168)['n']

    def fbase(q):
        return expit(e-np.hypot(mchi,D0*q)/D0)

    def measure(order):
        q0,w=quad(order)
        y=(1+q0)*np.sqrt(120.)/2
        q=y*y
        p=scale*q
        E=np.hypot(mchi,p)
        K=p*p/(E+mchi)
        F=fbase(q)
        M=np.exp(3*(x0+span))*2*scale**3/np.pi**2*w*np.sqrt(120.)*y**5/n0
        W=windows(q)
        basis=np.stack((M,M*K,M*(p/E)**2))
        tail=W[:,4:].sum(axis=1)
        def totals(f):
            return np.r_[basis@f,(basis[1]*tail)@f]
        return q,W,F,basis,tail,totals

    _,B,f,m,t,tot=measure(152)
    normal=m@f
    weight=B*(f*(1-f))[:,None]
    A=(m@weight)/normal[:,None]
    C=(m[1]*t)@weight
    _,singular,R=np.linalg.svd(A,full_matrices=False)
    c=C-R.T@(R@C)
    if np.linalg.norm(c)<1e-10 or singular[-1]<1e-8:
        raise ArithmeticError('Need a resolved tail direction outside the constrained moment span')
    c/=np.max(abs(c))
    if C@c<0.:
        c=-c
    if np.max(abs(A@c))>1e-13:
        raise ArithmeticError('The induced shape direction must leave all three moments unchanged')
    def occ(v):
        def shape(E):
            q=np.sqrt(np.maximum(E**2-mchi*mchi,0.))/scale
            F=fbase(q)
            return F+F*(1-F)*(windows(q)@v)
        return shape

    fine_portal=PositivePortal((17,44,32),tail=70.)
    ref=phase(fine_portal,now,scale,occ(np.zeros(len(c))))[1,1]
    h=2e-3
    g=np.array([(phase(fine_portal,now,scale,occ(h*u))[1,1]-
                 phase(fine_portal,now,scale,occ(-h*u))[1,1])/(2*h*ref)
                for u in np.eye(len(c))])
    ans=linprog(-g,A_eq=A,b_eq=np.zeros(3),bounds=[(-1.,1.)]*len(c),method='highs')
    if not ans.success or max(abs(ans.x))>1.+1e-14 or max(abs(A@ans.x))>1e-13:
        raise ArithmeticError('Exact null-space bounded response optimization')
    cases=[]
    for name,direction in (('tail_window',c),('inverse_energy',ans.x)):
        outputs=[]
        for n,fine in ((152,False),(224,True)):
            _,W,F,_,_,totals=measure(n)
            P=PositivePortal((17,44,32) if fine else (13,36,26),tail=70. if fine else 65.)
            u=totals(F)
            saved=[]
            for s in (-1,0,1):
                G=F+s*EPSILON*F*(1-F)*(W@direction)
                if min(G)<0. or max(G)>1.:
                    raise ArithmeticError('Pauli capacity violated')
                moments=totals(G)
                delta=moments/u-1.
                if np.max(abs(delta[:3]))>4e-12:
                    raise ArithmeticError('Three moments must agree across both fixed numerical rules')
                rr=phase(P,now,scale,occ(s*EPSILON*direction))
                saved.append(dict(shape_multiplier=s,physical_totals=moments.tolist(),
                                  relative_to_center=delta.tolist(),rate=rr.tolist()))
            outputs.append(saved)
        def data(r):
            return np.asarray([u['rate'] for u in r])
        a,b=map(data,outputs)
        diff=float(np.max(abs(a/b-1.)))
        mid=outputs[-1]
        slope=(b[-1,1,1]-b[0,1,1])/(2*EPSILON*ref)
        if diff>2e-7 or abs(slope-g@direction)>1e-9:
            raise ArithmeticError('Resolved directed moments and exact quadratic-rate derivative')
        cases.append(dict(objective=name,null_coefficients=direction.tolist(),shapes=mid,
                          inverse_energy_relative_symmetric_slope=float(slope),directed_rate_order_discrepancy=diff))
    if cases[1]['inverse_energy_relative_symmetric_slope']<=abs(cases[0]['inverse_energy_relative_symmetric_slope']):
        raise ArithmeticError('Optimized direction must improve the inverse-energy split')
    return dict(scope='Explicit different positive spectra at equal number, kinetic energy and mean squared speed; no claim they are actual dynamical states.',
                prior_sha256=PIN,eos_sha256=EOS,epsilon=EPSILON,end_x=x0+span,visible_T=now,
                constraint_singular_values=singular.tolist(),
                fields=['number','kinetic energy','count-weighted squared speed','smooth q8 tail kinetic energy'],
                inverse_energy_basis_gradient=g.tolist(),cases=cases)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('prior',type=Path)
    p.add_argument('--target',type=float,default=.0107)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
