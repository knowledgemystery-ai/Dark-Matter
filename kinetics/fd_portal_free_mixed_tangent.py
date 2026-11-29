"""Resolve mixed second-order responses with separate rate-channel drivers."""
import argparse
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit

from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_fixed_chart_pair_feedback import GAUSS
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_late_temperature_derivatives import elastic_derivative,pair_derivative
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi,redistrib,elastic_response
from fd_portal_pair_projection_core import project
from fd_portal_pair_feedback_direct_tangent import response as pair_response
from fd_portal_collisionless_hubble_weight import free_background
from fd_portal_late_bath_tangent import linear_thermodynamic_state
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel


def feedback_terms(baseline,pauli,temperature,delta_H_over_H):
    """Differentiate the source numerator and the inverse H time conversion."""
    expansion=-baseline*delta_H_over_H
    return np.stack((pauli,temperature,expansion,pauli+temperature+expansion))


def run(eos,restart,radial=256,segments=24,fine=False,background="free"):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(restart.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Require exact restart and EOS')
    x0,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    po,pc,nodes,eo,ec=((21,52,40),75.,192,28,42.) if fine else ((17,44,32),70.,168,22,35.)
    p=PositivePortal(po,tail=pc)
    c=CombinedExpansion(sm,p,nodes)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),radial+1))
    edges=np.r_[0.,(q[:-1]+q[1:])/2,64.]
    V=2*D0**3/(3*np.pi**2)*np.diff(edges**3)
    n0=evaluate(.9,0.,nodes=168)['n']
    norm=np.exp(3*x0)/n0
    def E(q,x):
        return np.hypot(mchi,D0*q*np.exp(-x))
    def qp(E,x):
        return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(x)/D0
    def f(E,x):
        return expit(e0-np.hypot(mchi,D0*qp(E,x))/D0)
    @lru_cache(maxsize=1024)
    def state(x):
        T,z,l=c.drift_chart([T0,e0,l0],x)
        rs,_,ss,cv=sm.state(T)
        if background=='free':
            r0=free_background(x,D0,e0,192,96.)[1]
        elif background=='common':
            r0=c.bath([z,l])['rho']
        else:
            raise ValueError(background)
        cos=hubble(rs,r0)
        return T,np.exp(l),rs+r0,ss,cv,np.exp(3*x)/cos
    def deposit(z,w,piv):
        ok,i,v=project(z,piv)
        o=np.zeros_like(q)
        for b,a in zip(i,v,strict=True):
            o+=np.bincount(b.ravel(),weights=(w*a*ok).ravel(),minlength=len(q))
        return o
    def pair(T,D,x,deriv=False):
        a,b,U,R=(pair_derivative if deriv else event_arrays)(p,T,D)
        A,B=f(a,x),f(b,x)
        F,I=U*(1-A)*(1-B),R*A*B
        return a,b,F,I
    def anchor(x):
        T,D,_,s,cv,H=state(x)
        piv=E(q,x)
        a,b,F,I=pair(T,D,x)
        good=(a<=piv[-1])&(b<=piv[-1])
        w=(F-I)*good
        out=np.stack((deposit(a,w,piv)+deposit(b,w,piv),np.zeros_like(q)))
        p_heat=w@(a+b)
        e_heat=0.; escaped=0.; el=0.
        for m in leptons:
            for a,W in elastic_rows(T,D,m,eo,ec):
                A=f(a,x)
                z=W*A[:,:,None]*(1-A[:,None,:])
                good=(a<=piv[-1])
                good=good[:,:,None]&good[:,None,:]
                g=redistrib(z*good)
                out[1]+=deposit(a,g,piv)
                e_heat+=np.sum(a*g)
                escaped+=z[~good].sum()
                el+=z.sum()
        Q=np.array([p_heat,e_heat])*H
        out*=H
        defect=float(np.max(abs(out@piv-Q)/np.maximum(np.abs(Q),1e-290)))
        if defect>3e-12:
            raise ArithmeticError('Projected endpoint and exact-source energy disagree')
        return out,-Q/T,Q,defect,float(escaped/el)
    def obs(a,b,x):
        qa,qb=qp(a,x),qp(b,x)
        pa,pb=D0*qa*np.exp(-end),D0*qb*np.exp(-end)
        ka=pa*pa/(np.hypot(mchi,pa)+mchi)
        kb=pb*pb/(np.hypot(mchi,pb)+mchi)
        w=lambda u:expit(np.log(np.maximum(u,1e-200)/32)/.18)
        return np.stack((np.full_like(pa,2.),ka+kb,ka*w(qa)+kb*w(qb)),axis=1)
    def m(T,D,x,g,deriv=False):
        a,b,U,R=(pair_derivative if deriv else event_arrays)(p,T,D)
        fa,fb=f(a,x),f(b,x)
        wa=obs(a,b,x)
        keep=(a<=E(q[-1],x))&(b<=E(q[-1],x))
        z=((U*(1-fa)*(1-fb)-R*fa*fb)*keep)@wa
        zp=np.zeros(3)
        if not deriv:
            qa,qb=qp(a,x),qp(b,x)
            ga=np.interp(qa,q,g)
            gb=np.interp(qb,q,g)
            zp=(pair_response(U,R,fa,fb,ga,gb).sum(axis=0)*keep)@wa
        elastic=np.zeros(3); ep=elastic.copy(); count_check=0.
        for ml in leptons:
            for e,W in (elastic_derivative if deriv else elastic_rows)(T,D,ml,eo,ec):
                h=f(e,x)
                WT=W*h[:,:,None]*(1-h[:,None,:])
                u=qp(e,x)
                ps=D0*u*np.exp(-end)
                K=ps*ps/(np.hypot(mchi,ps)+mchi)
                G=K*expit(np.log(np.maximum(u,1e-200)/32)/.18)
                mask=e<=E(q[-1],x)
                both=mask[:,:,None]&mask[:,None,:]
                r=redistrib(WT*both)
                elastic[1:]+=np.array([np.sum(r*K),np.sum(r*G)])
                if not deriv:
                    ge=np.interp(u.ravel(),q,g).reshape(u.shape)
                    w=elastic_response(h,ge,W)*both
                    dn=redistrib(w)
                    count_check=max(count_check,float(abs(dn.sum())/max(abs(w).sum(),1e-290)))
                    ep[1:]+=np.array([np.sum(dn*K),np.sum(dn*G)])
        return np.stack((z,elastic)),np.stack((zp,ep)),count_check
    x=np.linspace(0.,end,segments+1)
    hist=np.zeros((2,len(q))); ent=np.zeros(2); source=ent.copy(); workD=ent.copy(); workS=ent.copy()
    corrections=np.zeros((2,4,2,3)); base=np.zeros((2,3)); count_check=0.
    po4,w4=leggauss(4); po4=(1+po4)/2; w4/=2
    prior=anchor(0.)
    rows=[]
    err=0.; defect=0.; max_cut=0.
    for a,b in zip(x[:-1],x[1:],strict=True):
        h=b-a
        current=anchor(b)
        def integrals(t):
            # One interpolated fermion injection drives both dark energy
            # and visible entropy; no independent midpoint heat levels.
            Q=np.zeros(2); S=Q.copy()
            for y,w in zip(po4*t,w4*t*h,strict=True):
                u=a+h*y
                shell=(1-y)*prior[0]+y*current[0]
                dQ=shell@E(q,u)
                Q+=w*dQ
                S-=w*dQ/state(u)[0]
            return Q,S
        for t in GAUSS:
            u=a+h*t; w=h/2
            occ=hist+h*(prior[0]*t+(current[0]-prior[0])*t*t/2)
            se=ent+integrals(t)[1]
            T,D,rho,s,cv,H=state(u)
            p_m=D0*q*np.exp(-u)
            U_d=occ@np.hypot(mchi,p_m)
            dt,U_s,dh,_=linear_thermodynamic_state(u,T,cv,rho,se,U_d)
            workD+=w*(occ@(p_m*p_m/np.hypot(mchi,p_m)))
            workS+=w*(3*s/cv*U_s)
            derivative=m(T,D,u,occ[0]/V,True)[0]
            for j in range(2):
                Q,P,count=m(T,D,u,occ[j]/V)
                R=derivative*(dt[j]/T)
                count_check=max(count_check,count)
                if j==0:
                    base+=w*H*Q
                corrections[j]+=w*H*feedback_terms(Q,P,R,dh[j])
        hist+=h*(prior[0]+current[0])/2
        qadd,eadd=integrals(1.)
        ent+=eadd
        source+=qadd
        T,D,rho,s,cv,H=state(b)
        U_d=hist@E(q,b)
        _,U_s,delta_H,delta_T=linear_thermodynamic_state(b,T,cv,rho,ent,U_d)
        normE=np.maximum(abs(source),1e-290)
        echeck=[abs(U_d+workD-source)/normE,abs(U_s+workS+source)/normE]
        err=max(err,float(np.max(echeck)))
        defect=max(defect,prior[3],current[3])
        max_cut=max(max_cut,prior[4],current[4])
        rows.append(dict(dx=b,T=T,relative_temperature_change=delta_T.tolist(),relative_H_change=delta_H.tolist(),
                         deposited_dark_comoving_energy=U_d.tolist(),visible_comoving_energy_shift=U_s.tolist(),
                         ledger_relative_error=np.asarray(echeck).tolist()))
        prior=current
    return dict(
        scope='Separate first-order pair and elastic histories, each driving the two measured kernels through Pauli, visible T and H. No live scalar.',
        radial=radial,segments=segments,pair_orders=list(po),elastic_order=eo,
        columns=['number','endpoint kinetic','smooth q>32 endpoint kinetic'],
        background=background,feedback_tags=['Pauli','visible T derivative','expansion log H correction','sum'],
        rate_channels=['pair','elastic'],
        linear_per_original_dark_count=(base*norm).tolist(),
        derivative_feedback_per_original_dark_count=(corrections*norm).tolist(),
        feedback_axes=['driver kernel','mechanism','measured kernel','observable'],
        total_relative_to_combined_linear=(corrections.sum(axis=(0,2))/base.sum(axis=0)).tolist(),
        mixed_relative_to_combined_linear=((corrections[0,:,1]+corrections[1,:,0])/base.sum(axis=0)).tolist(),
        max_pressure_work_ledger_relative_error=err,max_anchor_energy_conservation_defect=defect,
        largest_elastic_gross_outside_fraction=max_cut,elastic_second_order_number_check=count_check,
        rows=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--radial',type=int,default=256)
    p.add_argument('--segments',type=int,default=24)
    p.add_argument('--fine',action='store_true')
    p.add_argument('--background',choices=('common','free'),default='free')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
