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
    for x in grid:
        T,_,ell=chart.drift_chart([T0,eta,l0],x)
        D=np.exp(ell)
        H=hubble(s.state(T)[0],free_background(x,d,eta,168,96.)[1])
        A=np.zeros((3*n*n,5))
        for f,m in enumerate(leptons):
            for E,W in elastic_rows(T,D,m,28,42.):
                q=np.sqrt((E-mchi)*(E+mchi))*np.exp(x)/d
                h=expit(eta-np.hypot(mchi,d*q)/d)
                valid=q<=edges[-1]
                J=W*h[:,:,None]*(1-h[:,None,:])*(valid[:,:,None]&valid[:,None,:])
                ind=np.clip(np.searchsorted(edges,q,side='right')-1,0,n-1)
                b=f*n*n+np.minimum(ind[:,:,None],ind[:,None,:])*n+np.maximum(ind[:,:,None],ind[:,None,:])
                V=weights(q,pref)[0]
                K=V[:,:,0]; U=V[:,:,1]
                P=(pref*q)**2/(3*np.hypot(mchi,pref*q))
                def diff(v): return v[:,None,:]-v[:,:,None]
                for i,g in enumerate((diff(E),diff(K),diff(P),diff(U),abs(diff(U)))):
                    A[:,i]+=np.bincount(b.ravel(),weights=(J*g).ravel(),minlength=len(A))
        rows.append(A*np.exp(3*x)/H)
    M=simpson(np.asarray(rows),x=grid,axis=0)
    return certify(M,edges)


def certify(M,edges):
    M=np.asarray(M)
    S=M.sum(axis=0)
    control=np.max(abs(M[:,:3]),axis=0)
    obj=M[:,3]/np.max(abs(M[:,3]))
    # Homogeneity gives derivative per unit box width; scale only in output.
    out={}
    for active in ([0],[0,1],[0,1,2]):
        eq=(M[:,active]/control[active]).T
        x=linprog(-obj,A_eq=eq,b_eq=[0.]*len(active),bounds=[(-1.,1.)]*len(M),method='highs',
                  options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
        if not x.success or max(abs(eq@x.x))>1e-8:
            raise ArithmeticError("Moment-held sensitivity optimization did not close")
        # HiGHS marginals are the dual certificate of this scaled minimum.
        dual=x.upper.marginals.sum()-x.lower.marginals.sum()
        resid=-obj-eq.T@x.eqlin.marginals-x.upper.marginals-x.lower.marginals
        gap=abs(x.fun-dual)
        if gap>1e-8 or max(abs(resid))>1e-8 or max(x.upper.marginals)>1e-8 or min(x.lower.marginals)<-1e-8:
            raise ArithmeticError("Numerical dual witness did not close")
        d=x.x@M
        out[str(active)]=dict(units_per_one_percent_rate_box=float(d[3]*.01/S[3]),
            signed_constraint_defects=list((eq@x.x).tolist()),numerical_primal=float(x.fun),scaled_primal_dual_gap=float(gap),
            symmetric_relative_rate_witness=x.x.tolist())
    return dict(edges=edges.tolist(),reference_columns=['local_heat','endpoint_kinetic','endpoint_pressure','warm_kinetic','warm_abs_activity'],
                reference_values=S.tolist(),per_bin_signed=M.tolist(),tests=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--segments',type=int,default=32)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
