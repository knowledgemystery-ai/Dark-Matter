"""Static, pair-symmetric reweighting in the frozen retained elastic kernel."""
import argparse,json
from hashlib import sha256
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import linprog
from scipy.special import expit
from fd_portal_nonthermal_elastic_jump import (EOS,PIN,StandardModel,CombinedExpansion,
    free_background,hubble,mchi,PositivePortal,weights,elastic_rows,leptons)


def run(eos,restart,segments=32):
    for path,h in ((eos,EOS),(restart,PIN)):
        if sha256(path.read_bytes()).hexdigest()!=h:
            raise ValueError('Use exact frozen chart inputs')
    _,T0,eta,l0,*_=json.loads(restart.read_bytes())['live'][-1]
    d=np.exp(l0)
    s=StandardModel(eos)
    chart=CombinedExpansion(s,PositivePortal((21,52,40),75.),192)
    end=np.log(s.state(T0)[2]/s.state(.0107)[2])/3
    pref=d*np.exp(-end)
    grid=np.linspace(0,end,segments+1)
    rows=[]
    edges=np.array([0.,2.,4.,6.,8.,10.,12.,16.,20.,24.,32.,48.,64.])
    n=len(edges)-1
    thresholds=(16.,24.,32.,40.,48.)
    for x in grid:
        T,_,ell=chart.drift_chart([T0,eta,l0],x)
        D=np.exp(ell)
        H=hubble(s.state(T)[0],free_background(x,d,eta,168,96.)[1])
        A=np.zeros((3*n*n,3+len(thresholds)))
        for f,m in enumerate(leptons):
            for E,W in elastic_rows(T,D,m,28,42.):
                q=np.sqrt((E-mchi)*(E+mchi))*np.exp(x)/d
                h=expit(eta-np.hypot(mchi,d*q)/d)
                valid=q<=edges[-1]
                J=W*h[:,:,None]*(1-h[:,None,:])*(valid[:,:,None]&valid[:,None,:])
                ind=np.clip(np.searchsorted(edges,q,side='right')-1,0,n-1)
                b=f*n*n+np.minimum(ind[:,:,None],ind[:,None,:])*n+np.maximum(ind[:,:,None],ind[:,None,:])
                V=weights(q,pref)[0]
                K=V[:,:,0]; U=[K*expit(np.log(np.maximum(q,1e-200)/p)/.18) for p in thresholds]
                P=(pref*q)**2/(3*np.hypot(mchi,pref*q))
                def diff(v): return v[:,None,:]-v[:,:,None]
                for i,g in enumerate((diff(E),diff(K),diff(P),*[diff(g) for g in U])):
                    A[:,i]+=np.bincount(b.ravel(),weights=(J*g).ravel(),minlength=len(A))
        rows.append(A*np.exp(3*x)/H)
    M=simpson(np.asarray(rows),x=grid,axis=0)
    return optimize_spectral(M,edges,thresholds)


def optimize_spectral(M,edges,thresholds):
    M=np.asarray(M)
    S=M.sum(axis=0)
    scale=np.max(np.abs(M),axis=0)
    result=[]
    groups=[((0,1,2),5)]+[((0,1,2,5),i) for i in (3,4,6,7)]
    for inds,k in groups:
        A=(M[:,inds]/scale[list(inds)]).T
        c=-M[:,k]/scale[k]
        z=linprog(c,A_eq=A,b_eq=np.zeros(len(inds)),bounds=[(-1.,1.)]*len(M),method='highs',
                  options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not z.success or np.max(np.abs(A@z.x))>1e-8:
            raise ArithmeticError('Ungrounded moment result')
        dual=z.upper.marginals.sum()-z.lower.marginals.sum()
        residue=c-A.T@z.eqlin.marginals-z.upper.marginals-z.lower.marginals
        if abs(z.fun-dual)>1e-8 or np.max(abs(residue))>1e-8:
            raise ArithmeticError('No numerical dual witness')
        change=z.x@M
        result.append(dict(held_columns=list(inds),maximized_column=k,witness=z.x.tolist(),signed_change_over_reference=(.01*change/S).tolist()))
    return dict(edges=edges.tolist(),thresholds=list(thresholds),columns=['local heat','endpoint kinetic','endpoint pressure',*thresholds],
                baseline=S.tolist(),per_bin=M.tolist(),optimizations=result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--segments',type=int,default=32)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
