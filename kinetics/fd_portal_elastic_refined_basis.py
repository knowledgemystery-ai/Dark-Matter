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


def run(eos,restart,segments=32,split_bins=False,tape=None):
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
    if split_bins:
        edges=np.sort(np.r_[edges,.5*(edges[1:]+edges[:-1])])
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
    heat=np.asarray(rows)[:,:,0]
    if tape is not None:
        tape.write_text(json.dumps(dict(integrated=M.tolist(),edges=edges.tolist(),heat=heat.tolist()),separators=(',',':'))+'\n')
    return optimize(M,edges,heat)


def optimize(M,edges,heat):
    M=np.asarray(M)
    heat=np.asarray(heat)
    W=M[:,5]
    obj=-W/np.max(abs(W))
    local=heat/np.sum(abs(heat),axis=1)[:,None]
    global_rows=M[:,:3].T
    global_rows=global_rows/np.max(np.abs(global_rows),axis=1)[:,None]
    out={}
    for name,rows in [('integrated',global_rows),('time_local',np.r_[global_rows,local])]:
        _,sing,vt=np.linalg.svd(rows,full_matrices=False)
        rank=int(np.sum(sing>sing[0]*1e-11))
        basis=vt[:rank]
        ub=np.r_[rows,-rows]*1e2
        bound=np.full(len(ub),5e-7)
        x=linprog(obj,A_eq=basis,b_eq=np.zeros(rank),A_ub=ub,b_ub=bound,
            bounds=[(-1.,1.)]*len(M),method='highs',
            options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
        if not x.success:
            raise ArithmeticError('Constrained solver did not close')
        if np.max(abs(rows@x.x))>1e-8:
            raise ArithmeticError('Original rows not held to numerical tolerance')
        dual=x.upper.marginals.sum()-x.lower.marginals.sum()+bound@x.ineqlin.marginals
        resid=obj-basis.T@x.eqlin.marginals-ub.T@x.ineqlin.marginals-x.upper.marginals-x.lower.marginals
        if np.max(x.upper.marginals)>1e-8 or np.min(x.lower.marginals)<-1e-8 or np.max(x.ineqlin.marginals)>1e-8:
            raise ArithmeticError('Dual multiplier has an incorrect sign')
        enclosure=float(abs(x.fun-dual)+np.sum(abs(resid)))
        if enclosure>1e-3:
            raise ArithmeticError(("Loose scaled dual enclosure",name,enclosure))
        out[name]=dict(rank=rank,relative_singular_values=(sing/sing[0]).tolist(),witness=x.x.tolist(),
            shift_over_warm_for_one_percent=float(.01*x.x@W/W.sum()),
            local_heat_leakage_scaled_by_local_activity=(.01*(local@x.x)).tolist(),
            max_original_scaled_residual=float(np.max(abs(rows@x.x))),
            scaled_dual_gap=float(abs(x.fun-dual)),scaled_dual_residual_enclosure=enclosure)
    return dict(edges=edges.tolist(),baseline=M.sum(axis=0).tolist(),per_bin=M.tolist(),
                local_normalized_heat=local.tolist(),cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('restart',type=Path)
    p.add_argument('--segments',type=int,default=32)
    p.add_argument('--split-bins',action='store_true')
    p.add_argument('--tape',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
