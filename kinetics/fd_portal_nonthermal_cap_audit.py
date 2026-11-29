"""Independently sum omitted positive/directed panels on the frozen late chart."""
import argparse,json
from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.integrate import simpson
from scipy.special import expit

from fd_portal_finite_nonthermal_bath import (EOS,PIN,StandardModel,CombinedExpansion,
    free_background,hubble,mchi,PositivePortal,event_arrays)
from fd_portal_pair_elastic_mixed_tangent import leptons
from fd_portal_nonthermal_cap_panels import ExtraPairBoostPanel,elastic_panel


def pair_audit(eos,restart,segments=16):
    for f,h in [(eos,EOS),(restart,PIN)]:
        if sha256(f.read_bytes()).hexdigest()!=h:
            raise ValueError("Require exact held-state inputs")
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    D0=np.exp(l0)
    sm=StandardModel(eos)
    orders=(21,52,40)
    base=PositivePortal(orders,tail=75.)
    chart=CombinedExpansion(sm,base,192)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    tail=ExtraPairBoostPanel(orders,old_cap=75.,new_cap=90.)
    cases=[[],[]]
    maxbound=0.
    x=np.linspace(0,end,segments+1)
    for t in x:
        T,_,l=chart.drift_chart([T0,e0,l0],t)
        D=np.exp(l)
        H=hubble(sm.state(T)[0],free_background(t,D0,e0,168,96.)[1])
        qlim=np.hypot(mchi,64*D0*np.exp(-t))
        maxbound=max(maxbound,2*(qlim-mchi)/max(T,D))
        factor=np.exp(3*t)/H
        def qmap(E): return np.sqrt((E-mchi)*(E+mchi))*np.exp(t)/D0
        def occ(E): return expit(e0-np.hypot(mchi,D0*qmap(E))/D0)
        def warm(E):
            q=qmap(E)
            p=D0*q*np.exp(-end)
            return p*p/(np.hypot(mchi,p)+mchi)*expit(np.log(np.maximum(q,1e-200)/32.)/.18)
        for dest,quad in zip(cases,(base,tail),strict=True):
            a,b,U,R=event_arrays(quad,T,D)
            valid=(a<=qlim)&(b<=qlim)
            f,g=occ(a[valid]),occ(b[valid])
            fw=U[valid]*(1-f)*(1-g);rv=R[valid]*f*g
            w=warm(a[valid])+warm(b[valid])
            dest.append(factor*np.array([(fw-rv).sum(),(fw+rv).sum(),
                     (fw-rv)@w,(fw+rv)@w,(fw-rv)@(a[valid]+b[valid]),(fw+rv)@(a[valid]+b[valid])]))
    integral=np.stack([simpson(np.asarray(a),x=x,axis=0) for a in cases])
    return dict(max_sample_kinematic_cap_bound=maxbound,labels=['pair net','pair gross','warm net','warm gross','heat net','heat gross'],
        original=integral[0].tolist(),added_panel=integral[1].tolist(),added_over_original=(integral[1]/integral[0]).tolist(),samples=len(x))


def elastic_audit(eos,restart,segments=16):
    for f,h in [(eos,EOS),(restart,PIN)]:
        if sha256(f.read_bytes()).hexdigest()!=h:
            raise ValueError("Require exact held-state inputs")
    _,T0,e0,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    D0=np.exp(l0)
    sm=StandardModel(eos)
    orders=(21,52,40)
    base=PositivePortal(orders,tail=75.)
    chart=CombinedExpansion(sm,base,192)
    end=np.log(sm.state(T0)[2]/sm.state(.0107)[2])/3
    windows=(((0.,42.),(0.,42.)),((0.,42.),(42.,52.)),((42.,52.),(0.,42.)),((42.,52.),(42.,52.)))
    cases=[[] for _ in windows]
    maxbound=0.
    x=np.linspace(0,end,segments+1)
    for t in x:
        T,_,l=chart.drift_chart([T0,e0,l0],t)
        D=np.exp(l)
        H=hubble(sm.state(T)[0],free_background(t,D0,e0,168,96.)[1])
        qlim=np.hypot(mchi,64*D0*np.exp(-t))
        maxbound=max(maxbound,2*(qlim-mchi)/max(T,D))
        factor=np.exp(3*t)/H
        def qmap(E): return np.sqrt((E-mchi)*(E+mchi))*np.exp(t)/D0
        def occ(E): return expit(e0-np.hypot(mchi,D0*qmap(E))/D0)
        def warm(E):
            q=qmap(E)
            p=D0*q*np.exp(-end)
            return p*p/(np.hypot(mchi,p)+mchi)*expit(np.log(np.maximum(q,1e-200)/32.)/.18)
        for dest,(ma,bo) in zip(cases,windows,strict=True):
            acc=np.zeros(4)
            for m in leptons:
                for E,W in elastic_panel(T,D,m,28,ma,bo):
                    h=occ(E)
                    gate=E<=qlim
                    J=W*h[:,:,None]*(1-h[:,None,:])*(gate[:,:,None]&gate[:,None,:])
                    M=warm(E)
                    dm=M[:,None,:]-M[:,:,None]
                    de=E[:,None,:]-E[:,:,None]
                    acc+=np.array([(J*dm).sum(),(J*abs(dm)).sum(),(J*de).sum(),(J*abs(de)).sum()])
            dest.append(factor*acc)
    integral=np.stack([simpson(np.asarray(a),x=x,axis=0) for a in cases])
    return dict(labels=['warm net','warm absolute activity','heat net','heat absolute activity'],
        panels=windows,values=integral.tolist(),added_over_original=(integral[1:]/integral[0]).tolist(),samples=len(x))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--mode',choices=('pair','elastic'),required=True)
    p.add_argument('--segments',type=int,default=32)
    options=vars(p.parse_args())
    fn={'pair':pair_audit,'elastic':elastic_audit}[options.pop('mode')]
    print(json.dumps(fn(**options),indent=2,allow_nan=False))
