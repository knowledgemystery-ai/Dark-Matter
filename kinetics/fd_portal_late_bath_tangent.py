"""Control-sized visible and expansion response to the late vacuum dark heat source."""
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
from fd_portal_pair_elastic_mixed_tangent import elastic_rows,leptons,mchi,redistrib
from fd_portal_pair_projection_core import project
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel


def linear_thermodynamic_state(x,T,cv,rho,delta_entropy,delta_dark_energy):
    """Return absolute dT, comoving dU_visible, fractional dH and dT/T."""
    dt=T*delta_entropy*np.exp(-3*x)/cv
    U=T*delta_entropy
    dh=(U+delta_dark_energy)/(2*np.exp(3*x)*rho)
    frac=delta_entropy*np.exp(-3*x)/cv
    return dt,U,dh,frac


def run(eos,restart,radial=256,segments=24,fine=False,analytic=False):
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
        r0=c.bath([z,l])['rho']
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
        out=deposit(a,w,piv)+deposit(b,w,piv)
        p_heat=w@(a+b)
        e_heat=0.; escaped=0.; el=0.
        for m in leptons:
            for a,W in elastic_rows(T,D,m,eo,ec):
                A=f(a,x)
                z=W*A[:,:,None]*(1-A[:,None,:])
                good=(a<=piv[-1])
                good=good[:,:,None]&good[:,None,:]
                g=redistrib(z*good)
                out+=deposit(a,g,piv)
                e_heat+=np.sum(a*g)
                escaped+=z[~good].sum()
                el+=z.sum()
        Q=(p_heat+e_heat)*H
        out*=H
        defect=abs(out@piv-Q)/max(abs(p_heat*H)+abs(e_heat*H),1e-290)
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
    def m(T,D,x,deriv=False):
        a,b,F,I=pair(T,D,x,deriv)
        z=(F-I)@obs(a,b,x)
        elastic=np.zeros(3)
        for ml in leptons:
            for e,W in (elastic_derivative if deriv else elastic_rows)(T,D,ml,eo,ec):
                h=f(e,x)
                WT=W*h[:,:,None]*(1-h[:,None,:])
                ps=D0*qp(e,x)*np.exp(-end)
                K=ps*ps/(np.hypot(mchi,ps)+mchi)
                G=K*expit(np.log(np.maximum(qp(e,x),1e-200)/32)/.18)
                r=redistrib(WT)
                elastic[1:]+=np.array([np.sum(r*K),np.sum(r*G)])
        return np.stack((z,elastic))
    x=np.linspace(0.,end,segments+1)
    hist=np.zeros_like(q); ent=0.; source=0.; workD=0.; workS=0.
    corrections=np.zeros((3,2,3)); base=np.zeros((2,3)); deriv_error=0.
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
            Q=0.; S=0.
            for y,w in zip(po4*t,w4*t*h,strict=True):
                u=a+h*y
                shell=(1-y)*prior[0]+y*current[0]
                dQ=E(q,u)@shell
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
            Q=m(T,D,u)
            changes=[]
            if analytic:
                change=m(T,D,u,True)*(dt/T)
                changes=[change,change]
            else:
                for eps in (2e-4,1e-4):
                    d=(m(T*(1+eps),D,u)-m(T*(1-eps),D,u))/(2*eps*T)
                    changes.append(d*dt)
                scale=np.maximum(np.sum(abs(Q),axis=0),1e-290)
                deriv_error=max(deriv_error,float(np.max(abs(changes[0]-changes[1])/scale)))
            base+=w*H*Q
            corrections+=w*H*np.stack((changes[1],-Q*dh,changes[1]-Q*dh))
        hist+=h*(prior[0]+current[0])/2
        qadd,eadd=integrals(1.)
        ent+=eadd
        source+=qadd
        T,D,rho,s,cv,H=state(b)
        U_d=hist@E(q,b)
        _,U_s,delta_H,delta_T=linear_thermodynamic_state(b,T,cv,rho,ent,U_d)
        normE=max(abs(source),1e-290)
        echeck=[abs(U_d+workD-source)/normE,abs(U_s+workS+source)/normE]
        err=max(err,max(echeck))
        defect=max(defect,prior[3],current[3])
        max_cut=max(max_cut,prior[4],current[4])
        rows.append(dict(dx=b,T=T,relative_temperature_change=delta_T,relative_H_change=delta_H,
                         deposited_dark_comoving_energy=U_d,visible_comoving_energy_shift=U_s,
                         ledger_relative_error=echeck))
        prior=current
    return dict(
        scope='First control with visible entropy and Hubble response linearly driven by fixed-chart fermion transfer. Scalar background unchanged; no live coupled bath.',
        radial=radial,segments=segments,pair_orders=list(po),elastic_order=eo,
        columns=['number','endpoint kinetic','smooth q>32 endpoint kinetic'],
        feedback_tags=['visible T derivative','expansion log H correction','sum'],
        rate_channels=['pair','elastic'],
        linear_per_original_dark_count=(base*norm).tolist(),
        derivative_feedback_per_original_dark_count=(corrections*norm).tolist(),
        derivative_feedback_relative_to_combined_linear=(corrections.sum(axis=1)/base.sum(axis=0)).tolist(),
        max_pressure_work_ledger_relative_error=err,max_anchor_energy_conservation_defect=defect,
        largest_elastic_gross_outside_fraction=max_cut,relative_derivative_rule_spread=deriv_error,
        rows=rows,**({'analytic_fixed_event_derivative':True} if analytic else {}))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--radial',type=int,default=256)
    p.add_argument('--segments',type=int,default=24)
    p.add_argument('--fine',action='store_true')
    p.add_argument('--analytic',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
