"""First-order nonthermal timelike source on a prescribed collision-off background."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import expit

from fd_number_heat_state_reference import evaluate,quad
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal,rule,leptons
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN,phase
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi

EDGES=np.array([1.,2.,4.,8.,16.,32.])


def windows(u):
    """Nonnegative, smooth, exact partition in q=p*exp(dx)/T_dark,restart."""
    f=expit(np.log(np.maximum(u,1e-200)[...,None]/EDGES)/.18)
    w=np.concatenate((1.-f[...,:1],f[...,:-1]-f[...,1:],f[...,-1:]),axis=-1)
    if np.min(w)<0. or np.max(abs(w.sum(axis=-1)-1.))>4e-15:
        raise ArithmeticError('Smooth windows fail positive partition')
    return w


def directional_table(p, Ts, Dgeom, occ, dx, stop, D0, speed=False, pressure=False):
    E,q,k,W,vi=p.geometry(max(Ts,Dgeom))
    z,w=rule(p.orders[2]);z=(z+1)/2;w=w/2
    leg=(3*z*z-1)/2
    angle=k[:,:,None]*np.sqrt(vi)[:,None,None]*z/2
    a=q[:,:,None]/2-angle
    b=q[:,:,None]/2+angle
    f0,f1=occ(a),occ(b)
    pg0=np.sqrt(np.maximum(a*a-mchi*mchi,0.))
    pg1=np.sqrt(np.maximum(b*b-mchi*mchi,0.))
    z0,z1=windows(pg0*np.exp(dx)/D0),windows(pg1*np.exp(dx)/D0)
    p0,p1=pg0*np.exp(dx-stop),pg1*np.exp(dx-stop)
    kin0=p0*p0/(np.hypot(p0,mchi)+mchi)
    kin1=p1*p1/(np.hypot(p1,mchi)+mchi)
    entries=[z0+z1,kin0[...,None]*z0+kin1[...,None]*z1,a[...,None]*z0+b[...,None]*z1]
    if speed:
        entries.append((p0**2/(p0**2+mchi**2))[...,None]*z0+(p1**2/(p1**2+mchi**2))[...,None]*z1)
    if pressure:
        entries.append((p0**2/(3*np.hypot(p0,mchi)))[...,None]*z0+(p1**2/(3*np.hypot(p1,mchi)))[...,None]*z1)
    moments=np.stack(entries,axis=-1)
    data=np.zeros((2,len(EDGES)+1,len(entries)))
    for m in leptons:
        use=E>2*m
        v=vi[use]
        fv=1-4*m*m/E[use]**2
        s=k[use,:,None]*np.sqrt(fv)[:,None,None]*z/2
        r0=(q[use,:,None]/2-s)/Ts
        r1=(q[use,:,None]/2+s)/Ts
        occv,emptyv=expit(-r0)*expit(-r1),expit(r0)*expit(r1)
        spin=((2/3)*v*fv/(3-v-fv+v*fv/3))[:,None,None]
        amp=W[use]*((1+2*m*m/E[use]**2)*np.sqrt(fv))[:,None]
        for i,(visible,dark) in enumerate(((occv,(1-f0)*(1-f1)),(emptyv,f0*f1))):
            g=(visible@w)[:,:,None]+spin*(visible@(w*leg))[:,:,None]*leg
            j=amp[:,:,None]*g*dark[use]*w
            if np.min(j)<0.:
                raise ArithmeticError('Underlying event weights must stay positive')
            data[i]+=np.einsum('ijk,ijklm->lm',j,moments[use],optimize=True)
    gold=phase(p,Ts,Dgeom,occ)
    totals=data.sum(axis=1)[:,(0,2)]
    check=np.max(abs(totals/(gold*np.array([2.,1.]))-1.))
    if check>3e-10:
        raise ArithmeticError(('Independent positive number/energy moment closure',check))
    return data,float(check)


def run(eos,ref,speed=False,pressure=False):
    if speed and pressure:
        raise ValueError("Select only one additional event moment")
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(ref.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Exact post-transition archive and EOS inputs required')
    x0,T0,eta0,ld0,*_=json.loads(ref.read_bytes())['live'][-1]
    D0=np.exp(ld0)
    s=StandardModel(eos)
    span=np.log(s.state(T0)[2]/s.state(.0107)[2])/3.
    n0=evaluate(.9,0.,nodes=168)['n']
    all_rules=[]
    for fine in (False,True):
        m=CombinedExpansion(s,PositivePortal((17,44,32) if fine else (13,36,26),tail=70. if fine else 65.),
                            168 if fine else 112)
        z,w=leggauss(5 if fine else 3)
        x=np.linspace(0.,span,17)
        results=np.zeros((2,len(EDGES)+1,3+int(speed or pressure)))
        err=0.
        for left,right in zip(x[:-1],x[1:],strict=True):
            h=(right-left)/2
            for dx,wt in zip((left+right)/2+h*z,h*w,strict=True):
                T,e,ld=m.drift_chart([T0,eta0,ld0],dx)
                D=np.exp(ld)
                H=hubble(s.state(T)[0],m.bath([e,ld])['rho'])
                def f(E):
                    pp=np.maximum(E*E-mchi*mchi,0.)*np.exp(2*dx)
                    return expit(eta0-np.sqrt(mchi*mchi+pp)/D0)
                a,check=directional_table(m.p,T,D,f,dx,span,D0,speed,pressure)
                results+=a*wt*np.exp(3*(x0+dx))/(n0*H)
                err=max(err,check)
        all_rules.append((results,err))
    a,af=all_rules
    denom=np.maximum(abs(af[0]).sum(axis=1,keepdims=True),1e-290)
    error=np.max(abs(a[0]-af[0])/denom)
    if error>1.5e-5:
        raise ArithmeticError(('Integrated smooth band comparison unresolved',error))
    # Redshifted unchanged background in the same comoving normalization.
    q,w=quad(168)
    y=(1+q)*np.sqrt(75.)/2
    p=D0*y*y
    f=expit(eta0-np.hypot(p,mchi)/D0)
    V=2*D0**3/np.pi**2*w*np.sqrt(75.)*y**5*f*np.exp(3*x0)/n0
    pf=p*np.exp(-span)
    kinetic=pf*pf/(np.hypot(pf,mchi)+mchi)
    b=[V@windows(p/D0),(V*kinetic)@windows(p/D0)]
    if speed:
        b.append((V*pf**2/(pf**2+mchi**2))@windows(p/D0))
    if pressure:
        b.append((V*pf**2/(3*np.hypot(pf,mchi)))@windows(p/D0))
    base=np.stack(b,axis=-1)
    net=af[0][0]-af[0][1]
    return dict(scope='First-order time-like-only source on fixed common-bath EOS/H chart and collisionless fermion occupation, no backreaction.',
                prior_sha256=PIN,eos_sha256=EOS,start_x=x0,end_x=x0+span,
                smooth_thresholds_in_restart_p_over_dark_T=EDGES.tolist(),log_transition_scale=.18,
                direction_fields=['positive production','inverse removal'],
                moments=['dark number','kinetic energy redshifted to endpoint','local creation/removal energy']+(['endpoint count-weighted squared speed'] if speed else (['endpoint pressure moment p^2/(3E)'] if pressure else [])),
                rates_per_original_dark_count=af[0].tolist(),net=net.tolist(),unchanged_background=base.tolist(),
                maximum_independent_local_moment_error=max(a[1],af[1]),scaled_cross_rule_error=float(error))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('ref',type=Path)
    p.add_argument('--speed',action='store_true')
    p.add_argument('--pressure',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
