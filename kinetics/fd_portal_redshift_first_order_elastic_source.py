"""Project the first elastic perturbation of a freely redshifted fermion shape."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit,roots_legendre

from boost_axis_elastic_heat_reference import integrate,leptons
from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshift_first_order_pair_source import EDGES,windows
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import V,mchi,gprod


def directed(T,Dgeom,occ,flavour,n,cut,dx,stop,D0,speed=False,pressure=False):
    M,u0=mchi/T,flavour/T
    hot=max(1.,Dgeom/T)
    r,w=roots_legendre(n)
    z=(1+r)*np.sqrt(cut*hot)/2
    dz=w*np.sqrt(cut*hot)*z
    ss=np.sqrt(1-r*r)
    phi=(np.arange(2*n)+.5)*np.pi/n
    angle=r[:,None,None]*r[None,:,None]+ss[:,None,None]*ss[None,:,None]*np.cos(phi)
    omega=w[:,None]*w[None,:]
    g=gprod/V**2
    val=np.zeros((len(EDGES)+1,3+int(speed or pressure)))
    count=0.
    direct=0.
    max_sum=0.
    for u,d_u in zip(M+u0+z*z,dz,strict=True):
        s=u*u
        p2=((u-M-u0)*(u+M+u0)*(u-M+u0)*(u+M-u0))/(4*s)
        t=-2*p2*(1-angle)
        t0=s-M*M-u0*u0
        spin=2*g*g*(t0*t0+(t0+t)**2+2*(M*M+u0*u0)*t)/(1-t/(V/T)**2)**2
        am=spin.mean(axis=2)*omega
        L=u+z*z
        P=np.sqrt((L-u)*(L+u))
        E=(L[:,None]*(s+M*M-u0*u0)/(2*u)+P[:,None]*np.sqrt(p2)*r)/u
        f=occ(E*T)
        v=expit(E-L[:,None])
        wgt=(f*v)[:,:,None]*((1-f)*(1-v))[:,None,:]*am
        phase=(d_u*dz*P*p2/u)[:,None,None]
        wgt*=phase
        if np.min(wgt)<0.:
            raise ArithmeticError('Directed elastic weights must be positive')
        q=np.sqrt(np.maximum((E*T)**2-mchi*mchi,0.))
        U=windows(q*np.exp(dx)/D0)
        qe=q*np.exp(dx-stop)
        energy=qe**2/(np.hypot(qe,mchi)+mchi)
        entries=[U,U*energy[...,None],U*(E*T)[...,None]]
        if speed:
            entries.append(U*(qe**2/(qe**2+mchi**2))[...,None])
        if pressure:
            entries.append(U*(qe**2/(3*np.hypot(qe,mchi)))[...,None])
        D=np.stack(entries,axis=-1)
        outgoing=wgt.sum(axis=1)
        incoming=wgt.sum(axis=2)
        val+=np.einsum('ik,iklm->lm',outgoing-incoming,D,optimize=True)
        count+=wgt.sum()
        direct+=np.sum(wgt*(E[:,None,:]-E[:,:,None]))*T
        max_sum=max(max_sum,float(abs(np.sum(outgoing-incoming))/max(wgt.sum(),1e-290)))
    pref=T**8*16/(256*np.pi**5)
    if count<=0. or abs(val[:,0].sum())>2e-12*count or abs(val[:,2].sum()-direct)>2e-12*count*T:
        raise ArithmeticError('Exact number and directed physical energy ledger')
    return val*pref,count*pref,direct*pref,max_sum


def run(eos,ref,speed=False,pressure=False):
    if speed and pressure:
        raise ValueError("Select only one additional event moment")
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(ref.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Exact post-transition state and EOS required')
    x0,T0,eta0,ld0,*_=json.loads(ref.read_bytes())['live'][-1]
    D0=np.exp(ld0)
    sm=StandardModel(eos)
    stop=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3.
    n0=evaluate(.9,0.,nodes=168)['n']
    out=[]
    for high in (False,True):
        n,cut=(28,42.) if high else (22,35.)
        stage=CombinedExpansion(sm,PositivePortal((17,44,32)),168)
        check=[]
        for m in leptons:
            actual,q,r,d=directed(T0,D0,lambda E:expit(eta0-E/D0),m,n,cut,0.,stop,D0)
            Q,S=integrate(T0,D0,eta0,m,n=n,cut=cut,return_event_moments=True)
            check.append(max(abs(q/S[0]-1.),abs(r/Q-1.)))
        if max(check)>5e-11:
            raise ArithmeticError('Independent FD elastic limit')
        x=np.linspace(0.,stop,9)
        z,w=leggauss(5 if high else 3)
        moment=np.zeros((len(EDGES)+1,3+int(speed or pressure)))
        exposure=0.; total_heat=0.; max_sum=0.
        for ll,rr in zip(x[:-1],x[1:],strict=True):
            h=(rr-ll)/2
            for d,q in zip((ll+rr)/2+h*z,h*w,strict=True):
                T,e,ld=stage.drift_chart([T0,eta0,ld0],d)
                D=np.exp(ld)
                H=hubble(sm.state(T)[0],stage.bath([e,ld])['rho'])
                scale=q*np.exp(3*(x0+d))/(n0*H)
                def occ(E):
                    return expit(eta0-np.sqrt(mchi*mchi+np.maximum(E*E-mchi*mchi,0.)*np.exp(2*d))/D0)
                for m in leptons:
                    a,b,c,merr=directed(T,D,occ,m,n,cut,d,stop,D0,speed,pressure)
                    moment+=a*scale
                    exposure+=b*scale
                    total_heat+=c*scale
                    max_sum=max(max_sum,merr)
        out.append((moment,exposure,total_heat,max(check),max_sum))
    l,d=out
    def variation(i):
        return float(np.max(abs(l[0][:,i]-d[0][:,i]))/(d[1]*(1. if i==0 or (i==3 and speed) else D0)))
    error=[variation(i) for i in range(3+int(speed or pressure))]
    if max(error)>9e-5 or abs(l[1]/d[1]-1.)>5e-5 or abs(d[0][:,0].sum())>3e-12*d[1]:
        raise ArithmeticError(('Integrated elastic shape comparison unresolved',error))
    return dict(scope='First-order elastic scattering on a fixed redshifted fermion and visible chart, no nonlinear feedback.',
               prior_sha256=PIN,eos_sha256=EOS,start_x=x0,end_x=x0+stop,
               smooth_thresholds_in_restart_p_over_dark_T=EDGES.tolist(),log_transition_scale=.18,
               moments=['dark number','kinetic energy redshifted to endpoint','local dark energy']+(['endpoint count-weighted squared speed'] if speed else (['endpoint pressure moment p^2/(3E)'] if pressure else [])),
               spectrum_net_per_original_count=d[0].tolist(),activity_per_original_count=d[1],
               local_heat_integral_per_original_count=d[2],fd_reference_disagreement=max(l[3],d[3]),
               maximum_local_conservation_defect=max(l[4],d[4]),cross_rule_disagreement=error,
               gross_activity_order_disagreement=abs(l[1]/d[1]-1.))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('ref',type=Path)
    p.add_argument('--speed',action='store_true')
    p.add_argument('--pressure',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
