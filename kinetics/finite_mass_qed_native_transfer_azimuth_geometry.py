"""Geometric conditioning of the two azimuth propagators on the local probes."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_timelike_pole_angular_reference import angular_knots
from finite_mass_qed_timelike_pole_batched_absorption_reference import spacelike_parent_minimum


def fixed_energy(M,m,w,k,t,v,T,A,energies):
    z=(energies*t-A/2)/v
    p=np.sqrt(np.maximum((energies-M)*(energies+M)-z*z,0.))
    a=T/v
    mu2=(w-k)*(w+k)
    L=mu2+2*(w*energies-k*z*a[2])
    R=mu2-2*(w*(energies-t)-k*(z*a[2]-T[2]))
    amp=2*k*p*a[0]
    if np.any(L<=abs(amp)) or np.any(-R<=abs(amp)):
        raise ArithmeticError('A real azimuth denominator zero would invalidate this diagnostic')
    return L,R,amp,z,p


def run(root,panel):
    meta,ch,Es=setup(root,panel)
    P,F=ch
    M,m=P.m,F.m
    q,w,k=(meta[j] for j in ('q','omega','k'))
    t=Es-w
    mu=np.sqrt((w-k)*(w+k))
    if not 0<mu<2*m:
        raise ArithmeticError('Timelike pole does not exclude real daughter propagator zeros')
    knots,_=angular_knots(ch,k,w,Es,q,allow_sum_boundaries=True)
    x,y=[roots_legendre(n)[0] for n in (8,8)]
    low=[]; err=0.; count=0
    for a,b in zip(knots[:-1],knots[1:],strict=True):
        for c in (a+b)/2+(b-a)*x/2:
            T=np.array([q*np.sqrt((1-c)*(1+c)),0.,q*c-k])
            v=np.linalg.norm(T)
            s=(t-v)*(t+v)
            if s>=0:
                continue
            A=M*M+s-m*m
            lo=(spacelike_parent_minimum(M,m,t,v,s) if t>=0 else
                (-A*t+v*np.sqrt(A*A-4*M*M*s))/(-2*s))
            hi=max(P.E[-1],F.E[-1]+t)
            if not lo<hi:
                continue
            borders=np.unique(np.clip(np.r_[lo,hi,P.E,F.E+t],lo,hi))
            a,b=borders[:-1],borders[1:]
            u=(a+b)/2
            f=np.r_[0.,P.f,0.][np.searchsorted(P.E,u)]
            g=np.r_[0.,F.f,0.][np.searchsorted(F.E,u-t)]
            keep=(f>0)|(g>0)
            if not np.any(keep):
                continue
            E=(u[keep,None]+(b-a)[keep,None]*y/2).ravel()
            L,R,B,z,p=fixed_energy(M,m,w,k,t,v,T,A,E)
            # Check the harmonic coefficients against the directly formed
            # photon-axis event p_z at a deterministic nonspecial angle.
            phi=.713
            pz=z*T[2]/v-p*T[0]/v*np.cos(phi)
            direct=np.stack([(w-k)*(w+k)+2*(w*E-k*pz),
                (w-k)*(w+k)-2*(w*(E-t)-k*(pz-T[2]))])
            analytic=np.stack([L+B*np.cos(phi),R-B*np.cos(phi)])
            defect=np.max(abs(direct-analytic)/np.maximum(abs(analytic),1e-60))
            err=max(err,float(defect))
            if err>3e-12:
                raise ArithmeticError('Azimuth denominator identity did not reproduce')
            ratio=np.array([abs(B)/L,abs(B)/(-R)])
            at=np.argmax(ratio,axis=1)
            count+=len(E)
            low.append([(float(ratio[j,i]),float(c),float(E[i])) for j,i in enumerate(at)])
    peaks=[max(z) for z in list(zip(*low,strict=True))]
    def row(x):
        r,c,E=x
        # Absolute harmonic coefficient decay of a single simple pole is
        # proportional to rho^n with rho=r/(1+sqrt(1-r^2)). No claim
        # about the squared total matrix element/weighted angular integral.
        rho=r/(1+np.sqrt((1-r)*(1+r)))
        return dict(max_amplitude_over_center=r,cosine_at_worst_grid_node=c,
                    parent_energy_at_worst_grid_node=E,decay_factor=float(rho),
                    simple_denominator_decay_at_azimuth_orders={str(n):float(rho**n) for n in (12,18,24)})
    return dict(panel=panel,q=q,medium_supported_radial_cosine_nodes=count,
                maximum_direct_harmonic_identity_defect=err,
                analytic_real_axis_denominator_margins=[float(mu*(mu+2*M)),float(mu*(2*m-mu))],
                first_propagator=row(peaks[0]),second_propagator=row(peaks[1]),
                scope='Unweighted denominator geometry on observed retained nodes, not a certified error for the full spin sum, off-node samples, or bridge integration.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    a=p.parse_args()
    print(json.dumps([run(a.root,i) for i in (2,227)],indent=2,allow_nan=False))
