"""Preserve the common-bath pair Fermi fixed point on a positive incidence mesh."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import expit

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_lepton_nullcline_cross import PositivePortal
from fd_portal_pair_incidence import compress
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_redshifted_shape_vs_fd import PIN
from fd_portal_pair_projection_probe import event_arrays
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi


def remap(p,a,b,F,R,T):
    mob=np.sqrt(F)*np.sqrt(R)
    G=compress(p,a,b,mob,mob)[0]
    ex=np.exp((p[:,None]+p[None,:])/(2*T))
    return G/ex,G*ex


def parts(F,R,f):
    u=1-f
    return np.stack((u*(F@u), f*(R@f)))


def entropy(F,R,f,p,T):
    z=np.log(f)-np.log1p(-f)+p/T
    u=1-f
    flow=F*u[:,None]*u[None,:]-R*f[:,None]*f[None,:]
    terms=-flow*(z[:,None]+z[None,:])/2
    return -(parts(F,R,f)[0]-parts(F,R,f)[1])@z,float(terms.sum()),float(terms.min())


def run(eos,restart,fine=False):
    for p,h in ((eos,EOS),(restart,PIN)):
        if sha256(p.read_bytes()).hexdigest()!=h:
            raise ValueError('Require exact archived inputs')
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    sm=StandardModel(eos)
    orders,cut,nodes=((21,52,40),75.,192) if fine else ((17,44,32),70.,168)
    portal=PositivePortal(orders,tail=cut)
    c=CombinedExpansion(sm,portal,nodes)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    D0=np.exp(l0)
    out=[]
    for dx in (0.,end/2,end):
        T,_,l=c.drift_chart([T0,e0,l0],dx)
        ea,eb,U,D=event_arrays(portal,T,np.exp(l))
        qa=np.sqrt(np.maximum((ea-mchi)*(ea+mchi),0.))*np.exp(dx)/D0
        qb=np.sqrt(np.maximum((eb-mchi)*(eb+mchi),0.))*np.exp(dx)/D0
        good=(qa<=64)&(qb<=64)
        fa=expit(e0-np.hypot(mchi,D0*qa)/D0)
        fb=expit(e0-np.hypot(mchi,D0*qb)/D0)
        w=np.array([U*(1-fa)*(1-fb),D*fa*fb])*good
        def kinetic(q):
            pf=D0*q*np.exp(-end)
            return pf*pf/(np.hypot(mchi,pf)+mchi)
        def obs(q):
            K=kinetic(q)
            return np.stack((np.ones_like(q),K,K*expit(np.log(np.maximum(q,1e-200)/32.)/.18)),axis=-1)
        base=w@(obs(qa)+obs(qb))
        fa0,fb0=expit(-ea/T),expit(-eb/T)
        A,B=U*(1-fa0)*(1-fb0),D*fa0*fb0
        direct_eq=float(abs(A-B).sum()/(A+B).sum())
        rows=[]
        for n in (64,128,256,512):
            q=3*np.sinh(np.linspace(0,np.arcsinh(64/3),n+1))
            p=np.hypot(mchi,D0*q*np.exp(-dx))
            eq=expit(-p/T)
            f=expit(e0-np.hypot(mchi,D0*q)/D0)
            per=[]
            for i,(F,R) in enumerate((compress(p,ea,eb,U,D)[:2],remap(p,ea,eb,U,D,T))):
                a,b=parts(F,R,eq)
                if i==0:
                    diff=a-b
                    tilt=expit(-p/T+1e-6*diff/max(abs(diff)))
                errors=np.sum(abs(a-b))/(a.sum()+b.sum())
                gh=parts(F,R,f)
                y=gh@obs(q)
                S,Z,L=entropy(F,R,f,p,T)
                U1,U2,V=entropy(F,R,tilt,p,T)
                if max(abs(S-Z),abs(U1-U2))/gh.sum()>1e-12:
                    raise ArithmeticError('Independent pair entropy ledgers do not close')
                if i==1 and (errors>2e-14 or min(L,V)/gh.sum()<-1e-13 or min(Z,U2)<=0.):
                    raise ArithmeticError('Restored pair equilibrium or entropy failed')
                low=parts(F,R,expit(-.25-p/T))
                high=parts(F,R,expit(.25-p/T))
                signs=[(low[0].sum()-low[1].sum())/low.sum(),(high[0].sum()-high[1].sum())/high.sum()]
                if not signs[0]>0.>signs[1]:
                    raise ArithmeticError('Pair amount must restore vanishing chemical potential at matched T')
                per.append(dict(equilibrium=float(errors),bias=(y/base-1).tolist(),
                              kinetic_chemical_entropy_scaled=float(S/gh.sum()),
                              near_equilibrium_tilt_entropy_scaled=float(U2/gh.sum()),signed_n_for_mu_tags=signs))
            rows.append(dict(n=n,naive=per[0],balanced=per[1]))
        out.append(dict(T=T,original_event_equilibrium_relative=direct_eq,grid=rows))
    return dict(scope='Held vacuum pair projections, common-T thermal and chemical checks only.',
                eos_sha256=EOS,restart_sha256=PIN,event_orders=list(orders),
                directional_bias_columns=['number','endpoint kinetic','smooth q>32 endpoint kinetic'],
                rows=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--fine',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
