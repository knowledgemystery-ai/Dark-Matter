"""An additive fixed-background displacement control, not linear matter transfer."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from archived_collisionless_streaming_reference import Background
from three_species_decay_onsager_reference import mp


def psd_inputs(files):
    """Require exactly three physical number-distribution inputs, in role order."""
    if len(files)!=3:
        raise ValueError("expected exactly joined, prompt and recoil PSDs")
    raw=[]
    for f in files:
        tab=np.loadtxt(f,ndmin=2)
        if tab.shape[0]<2 or tab.shape[1]!=2 or not np.all(np.isfinite(tab)):
            raise ValueError(f"{f}: expected a finite two-column PSD table")
        q,F=tab.T
        if np.any(q<=0.) or not np.all(np.diff(q)>0.) or np.any(F<0.):
            raise ValueError(f"{f}: PSD requires positive increasing q and nonnegative occupation")
        with np.errstate(over="ignore",invalid="ignore",under="ignore"):
            N0=np.trapezoid(F*q*q,q)
        if not np.isfinite(N0) or not N0>0.:
            raise ValueError(f"{f}: raw number moment must be finite and positive")
        raw.append((q,F))
    return raw


def run(eos,files):
    files=tuple(files)
    T=psd_inputs(files)
    b=Background(eos)
    ai=float(b.scale(.001))
    K=np.array([.1,.3,1.,2.,4.,8.,10.,20.])
    if (not np.isfinite(ai) or not 0.<ai<1/21 or
        not np.isfinite(b.T0) or not b.T0>0. or
        not np.isfinite(b.H0) or not b.H0>0.):
        raise ValueError("invalid reference background or initial scale factor")
    splines=[CubicSpline(x,y,extrapolate=False) for x,y in T]
    cases=[]
    for z in (0,5,20):
        af=1/(1+z)
        controls=[]
        for size in (1800,3500):
            lo=min(np.log(q[0]) for q,_ in T)
            hi=max(np.log(q[-1]) for q,_ in T)
            q=np.exp(np.linspace(lo,hi,size))
            V=np.concatenate([b.streams(x*b.T0,mp,ai,af,7) for x in np.array_split(q,8)])
            if V.shape!=q.shape or not np.all(np.isfinite(V)) or np.any(V<0.):
                raise ValueError("invalid geodesic displacement")
            zz=np.sinc(V[:,None]*K*b.H0/(100*np.pi))
            weights=[]
            for (x,_),s in zip(T,splines):
                inside=(q>=x[0]) & (q<=x[-1])
                y=s(q)
                if not np.all(np.isfinite(y[inside])):
                    raise ValueError("nonfinite in-support PSD interpolation")
                weights.append(np.maximum(0.,np.where(inside,y,0.))*q*q)
            W=np.array(weights)
            if not np.all(np.isfinite(W)):
                raise ValueError("nonfinite PSD quadrature weights")
            N=np.trapezoid(W,q,axis=1)
            if (not np.all(np.isfinite(N)) or not np.all(N>0.) or
                not np.isfinite(np.sum(N[1:]))):
                raise ValueError("PSD retained number moments must be finite and positive")
            val=np.trapezoid(W[:,:,None]*zz[None,:,:],q,axis=1)/N[:,None]
            expected=np.average(val[1:],axis=0,weights=N[1:])
            err=np.max(np.abs(val[0]-expected))
            if (not np.all(np.isfinite(val)) or not np.all(np.isfinite(expected)) or
                not np.isfinite(err) or not err<4e-7 or
                not np.min(val)>-.218 or not np.max(val)<=1.+1e-12):
                raise ValueError("displacement response fails the existing additivity or range gate")
            controls.append((val,expected,N,err))
        drift=np.max(abs(controls[0][0]-controls[1][0]))
        if not np.isfinite(drift) or not drift<3e-5:
            raise ValueError("displacement response fails the existing refinement gate")
        v,x,n,err=controls[-1]
        cases.append(dict(z=z,k_h_per_Mpc=K.tolist(),
              joined_prompt_recoil_displacement_characteristics=v.tolist(),
              weighted_two_component_characteristic=x.tolist(),
              recoil_number_fraction=float(n[2]/(n[1]+n[2])),
              max_absolute_joined_minus_split=float(err),max_refinement_drift=float(drift)))
    return dict(input_sha256=[hashlib.sha256(x.read_bytes()).hexdigest() for x in (eos,*files)],
         scope="Linear isotropic geodesic displacement characteristic (number-weighted j0 of k times free-streaming distance), without gravitational source terms or evolving perturbations. Exact linearity in the input number measure; this normalized response test alone does not certify absolute PSD addition or same-run provenance. Not a physical CLASS or total-matter transfer calculation.",cases=cases)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("eos",type=Path)
    p.add_argument("joined",type=Path)
    p.add_argument("prompt",type=Path)
    p.add_argument("recoil",type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.eos,[a.joined,a.prompt,a.recoil]),indent=2,allow_nan=False))
