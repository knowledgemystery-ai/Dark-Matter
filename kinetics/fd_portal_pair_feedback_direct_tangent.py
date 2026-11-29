"""Compute the leading tangent at original event momenta with reconstructed linear profiles."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_number_heat_state_reference import evaluate
from fd_portal_fixed_chart_pair_feedback import GAUSS, PAIR_PIN
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_projection_core import project
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi


def response(up, inv, a, b, da, db):
    return np.array([-up*((1-a)*db+(1-b)*da), -inv*(a*db+b*da)])


def run(eos,restart,prior,n=256,nt=32,mapped_energy=False,fine_events=False):
    if min(n,nt)<2:
        raise ValueError('Require at least two momentum and time intervals')
    for p,h in ((eos,EOS),(restart,PIN),(prior,PAIR_PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact reference inputs')
    x0,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    raw_prior=np.asarray(json.loads(prior.read_bytes())['net'])
    goal=np.r_[raw_prior[:,:2].sum(axis=0),raw_prior[-1,1]]
    norm=np.exp(3*x0)/evaluate(.9,0.,nodes=168)['n']
    sm=StandardModel(eos)
    orders,tail,nodes=((21,52,40),75.,192) if fine_events else ((17,44,32),70.,168)
    portal=PositivePortal(orders,tail=tail)
    c=CombinedExpansion(sm,portal,nodes)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
    edges=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    V=2*D0**3/(3*np.pi**2)*np.diff(edges**3)
    def energy(u):
        P=D0*u*np.exp(-end)
        return P*P/(np.hypot(P,mchi)+mchi)
    def event(x):
        T,e,l=c.drift_chart([T0,e0,l0],x)
        H=hubble(sm.state(T)[0],c.bath([e,l])['rho'])
        a,b,up,down=event_arrays(portal,T,np.exp(l))
        def qmap(E):
            return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(x)/D0
        q0,q1=qmap(a),qmap(b)
        def f(q):
            return expit(e0 - np.hypot(mchi,D0*q)/D0)
        return q0,q1,up*np.exp(3*x)/H,down*np.exp(3*x)/H,f(q0),f(q1)
    def tail_weight(q):
        return expit(np.log(np.maximum(q,1e-200)/32.)/.18)
    def coordinate(q):
        if not mapped_energy:
            return q
        P=D0*q*np.exp(-end)
        return P*P/(np.hypot(P,mchi)+mchi)
    anchor_error=[]
    def linear(x):
        a,b,F,R,fa,fb=event(x)
        k0,i,w=project(coordinate(a),coordinate(q))
        k1,j,v=project(coordinate(b),coordinate(q))
        weights=np.array([F*(1-fa)*(1-fb),R*fa*fb])*(k0&k1)
        res=np.zeros((2,len(q)))
        for k,h in zip(i+j,w+v,strict=True):
            for l in range(2):
                res[l]+=np.bincount(k,weights=weights[l]*h,minlength=len(q))
        err=float(np.max(abs(res.sum(axis=1)/(2*weights.sum(axis=1))-1)))
        if mapped_energy:
            err=max(err,float(np.max(abs((res@energy(q))/(weights@(energy(a)+energy(b)))-1))))
        if err>2e-12:
            raise ArithmeticError('Positive directional count/terminal kinetic deposit did not close')
        anchor_error.append(err)
        return (res[0]-res[1])/V
    t=np.linspace(0.,end,nt+1)
    z=np.zeros_like(q)
    L=linear(0.)
    accum=np.zeros((2,3))
    direct_linear=np.zeros((2,3))
    direct_excluded=np.zeros_like(direct_linear)
    for x,y in zip(t[:-1],t[1:],strict=True):
        h=y-x; R=linear(y)
        for s in GAUSS:
            g=z+h*(s*L+s*s*(R-L)/2)
            a,b,F,I,fa,fb=event(x+h*s)
            keep=(a<=q[-1])&(b<=q[-1])
            coord=coordinate(q)
            g0,g1=np.interp(coordinate(a),coord,g),np.interp(coordinate(b),coord,g)
            W=response(F,I,fa,fb,g0,g1)*keep
            A,B=energy(a),energy(b)
            pt=np.stack((np.full_like(a,2.), A+B, A*tail_weight(a)+B*tail_weight(b)),axis=1)
            accum+=h/2*(W@pt)
            baseline=np.array([F*(1-fa)*(1-fb),I*fa*fb])
            direct_linear+=h/2*(baseline*keep)@pt
            direct_excluded+=h/2*(baseline*(~keep))@pt
        z+=h*(L+R)/2
        L=R
    pmat=np.stack((V,V*energy(q),V*energy(q)*tail_weight(q)),axis=1)
    return {'cells':n,'segments':nt,'mapped_energy':mapped_energy,'event_orders':list(orders),'g1':(z@pmat).tolist(),
            'g2_direct':accum.tolist(),'g1_direct_each_direction':direct_linear.tolist(),
            'g2_direct_over_late_frozen_linear':(accum.sum(axis=0)/(z@pmat)).tolist(),
            'g2_direct_over_direct_linear':(accum.sum(axis=0)/(direct_linear[0]-direct_linear[1])).tolist(),
            'reported_linear_vs_pinned_direct_archive':((direct_linear[0]-direct_linear[1])*norm/goal-1).tolist(),
            'direct_excluded_fraction_by_direction':(direct_excluded/(direct_linear+direct_excluded)).tolist(),
            'directed_tangent_per_original_count':(accum*norm).tolist(),
            'maximum_exact_anchor_deposit_error':max(anchor_error),
            'normalised_eos_sha256':EOS, 'restart_sha256':PIN, 'first_order_sha256':PAIR_PIN}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('eos','restart','prior'):
        p.add_argument(key,type=Path)
    p.add_argument('--n',type=int,default=256)
    p.add_argument('--nt',type=int,default=32)
    p.add_argument('--mapped-energy',action='store_true')
    p.add_argument('--fine-events',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
