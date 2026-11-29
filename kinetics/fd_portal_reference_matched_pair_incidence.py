"""Preserve reference gross counts and pair detailed balance on the same mesh."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_balanced_pair_incidence import entropy,parts,remap
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_projection_core import project
from fd_portal_pair_projection_probe import event_arrays
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi


def odds_bracket(E,p,logodds,T):
    ok,(left,right),(u,v)=project(E,p)
    ell=logodds(p)+p/T
    logratio=logodds(E)+E/T
    den=np.expm1(ell[right]-ell[left])
    hi=np.divide(np.expm1(logratio-ell[left]),den,out=v.copy(),where=den!=0.)
    if np.any(ok&((hi<-2e-12)|(hi>1.+2e-12))) or np.any(ok&(den==0.)&(abs(logratio-ell[left])>2e-12)):
        raise ArithmeticError('Reference-odds coordinate does not bracket the admitted event')
    hi=np.clip(hi,0.,1.)
    return ok,(left,right),(1-hi,hi),logratio


def matched(p,a,b,U,T,logodds):
    """Project exact reference forward gross rate, then restore bare reverse balance."""
    ka,i,w,la=odds_bracket(a,p,logodds,T)
    kb,j,v,lb=odds_bracket(b,p,logodds,T)
    admitted=ka&kb
    exact=U*expit(-logodds(a))*expit(-logodds(b))*admitted
    nb=len(p)
    Y=np.zeros(nb*nb)
    B=expit(-logodds(p))
    for ii,wi in zip(i,w,strict=True):
        for jj,vj in zip(j,v,strict=True):
            raw=exact*wi*vj/(B[ii]*B[jj])
            Y+=np.bincount(nb*ii+jj,weights=raw,minlength=nb*nb)
    Z=Y.reshape(nb,nb)
    F=Z+Z.T
    R=F*np.exp((p[:,None]+p[None,:])/T)
    return F,R,exact,la+lb,admitted


def run(eos,restart,fine=False):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(restart.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Require exact restart and normalized EOS')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    orders,cut,nodes=((21,52,40),75.,192) if fine else ((17,44,32),70.,168)
    portal=PositivePortal(orders,tail=cut)
    c=CombinedExpansion(sm,portal,nodes)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    out=[]
    for x in (0.,end/2,end):
        T,_,l=c.drift_chart([T0,e0,l0],x)
        redscale=D0*np.exp(-x)
        if T<=redscale:
            raise ArithmeticError('Reference odds not guaranteed monotone on this held chart')
        a,b,U,D=event_arrays(portal,T,np.exp(l))
        def qmap(E):
            return np.sqrt(np.maximum((E-mchi)*(E+mchi),0.))*np.exp(x)/D0
        def ref(E):
            return e0-np.hypot(mchi,D0*qmap(E))/D0
        def obs(q):
            p=D0*q*np.exp(-end)
            K=p*p/(np.hypot(mchi,p)+mchi)
            return np.stack((np.ones_like(q),K,K*expit(np.log(np.maximum(q,1e-200)/32.)/.18)),axis=-1)
        weights=obs(qmap(a))+obs(qmap(b))
        A=U*expit(-ref(a))*expit(-ref(b))
        B=D*expit(ref(a))*expit(ref(b))
        rows=[]
        for n in (64,128,256,512):
            q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
            p=np.hypot(mchi,D0*q*np.exp(-x))
            F,R,W,ell,keep=matched(p,a,b,U,T,ref)
            direct=np.array([A*keep,B*keep])@weights
            predicted=W*np.exp(ell)
            ident=max(np.sum(abs(W-A*keep))/(A*keep).sum(),
                      np.sum(abs(predicted-B*keep))/(B*keep).sum())
            if ident>1e-12:
                raise ArithmeticError(('Original reciprocity or admitted support check failed',ident))
            entropy_ref=float((W*np.expm1(ell))@ell)
            eq=expit(-p/T)
            f=expit(ref(p))
            v=[]
            for a0,b0 in (remap(p,a,b,U,D,T),(F,R)):
                S=parts(a0,b0,f)
                d0,e0eq=parts(a0,b0,eq)
                err=float(np.sum(abs(d0-e0eq))/(d0+e0eq).sum())
                d,e,local=entropy(a0,b0,f,p,T)
                if max(err,abs(d-e)/abs(e))>2e-13 or local<-2e-13*abs(e):
                    raise ArithmeticError('Pair equilibrium and entropy do not close')
                v.append(dict(reference_directed_bias=(S@obs(q)/direct-1).tolist(),
                              reference_entropy_relative_to_original=float(e/entropy_ref-1),
                              thermal_pair_l1_relative_to_gross=err))
            if max(abs(np.array(v[1]['reference_directed_bias'])[:,0]))>2e-13:
                raise ArithmeticError('Reference counts are not exactly matched')
            if v[1]['reference_entropy_relative_to_original'] < -2e-13:
                raise ArithmeticError('Count-preserving remap violates entropy convexity')
            rows.append(dict(n=n,same_retained_forward_inverse_count=direct[:,0].tolist(),
                             exact_input_direction_identity_error=float(ident),
                             geometric=v[0],reference_matched=v[1]))
        out.append(dict(T=T,redshifted_dark_momentum_scale=redscale,grid=rows))
    return dict(scope='Held original-event reference-fitted positive pair projection. Frozen reference only, no nonlinear evolution.',
                eos_sha256=EOS,restart_sha256=PIN,event_orders=list(orders),
                moments=['number','endpoint kinetic','smooth q>32 endpoint kinetic'],
                directions=['forward production','inverse removal'],cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--fine',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
