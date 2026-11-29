"""Exact-count positive hull of the two directed warm energy moments."""
from itertools import combinations

import numpy as np


def solve(r,g,forward_only,inverse_weight=1.,chunk=16384):
    """Match the normalized [warm forward, warm inverse] point [1,1]."""
    if inverse_weight<=0 or chunk<1 or r.shape!=g.shape or r.shape[0]!=4 or r.shape!=forward_only.shape:
        raise ValueError('Require four paired corners and a positive metric')
    result=np.empty_like(r)
    feasible=np.empty(r.shape[1],dtype=bool)
    for i in range(0,r.shape[1],chunk):
        j=min(r.shape[1],i+chunk)
        result[:,i:j],feasible[i:j]=small(r[:,i:j],g[:,i:j],forward_only[:,i:j],inverse_weight)
    return result,feasible


def small(r,g,p,v):
    # Each pair of straddling ratios intersects the constraint in one point.
    n=r.shape[1]
    obs=np.stack((g,r*g*v),axis=0)
    aim=np.array([1.,v])[:,None]
    Q=[p]
    ok=[np.ones(n,dtype=bool)]
    for i,j in combinations(range(4),2):
        span=r[j]-r[i]
        t=np.divide(1-r[i],span,out=np.full(n,-1.),where=span!=0.)
        q=np.zeros_like(r)
        s=np.clip(t,0.,1.)
        q[i],q[j]=1-s,s
        Q.append(q)
        ok.append((t>=0)&(t<=1))
    if np.any(r==1):
        for i in range(4):
            z=np.zeros_like(r); z[i]=1.
            Q.append(z); ok.append(r[i]==1.)
    X=[np.sum(obs*q,axis=1)-aim for q in Q]
    out=p.copy()
    score=np.sum(X[0]**2,axis=0)
    # Explicit vertices ensure degenerate or empty-edge cases are handled.
    for q,x,pass_ in zip(Q,X,ok,strict=True):
        e=np.sum(x*x,axis=0)
        use=pass_&(e<score)
        out[:,use],score[use]=q[:,use],e[use]
    for i,j in combinations(range(len(Q)),2):
        d=X[j]-X[i]
        den=np.sum(d*d,axis=0)
        t=np.divide(-np.sum(d*X[i],axis=0),den,out=np.zeros(n),where=den>0)
        t=np.clip(t,0.,1.)
        y=X[i]+d*t
        s=np.sum(y*y,axis=0)
        use=ok[i]&ok[j]&(s<score)
        out[:,use]=(1-t[use])*Q[i][:,use]+t[use]*Q[j][:,use]
        score[use]=s[use]
    # Separately locate true interior targets; the closest point otherwise is an edge.
    for i,j,k in combinations(range(len(Q)),3):
        candidate=ok[i]&ok[j]&ok[k]&(score>1e-26)
        if not np.any(candidate):
            continue
        ia=np.flatnonzero(candidate)
        a=X[i][:,ia]
        b=X[j][:,ia]-a
        c=X[k][:,ia]-a
        x=b[0]*c[1]-b[1]*c[0]
        valid=abs(x)>1e-15*np.max(abs(np.vstack((b,c))),axis=0)**2
        u=np.divide(-a[0]*c[1]+a[1]*c[0],x,out=np.full(len(x),-1.),where=valid)
        w=np.divide(-b[0]*a[1]+b[1]*a[0],x,out=np.full(len(x),-1.),where=valid)
        take=(u>=0)&(w>=0)&(u+w<=1)
        ids=ia[take]
        if len(ids):
            q=(1-u[take]-w[take])*Q[i][:,ids]+u[take]*Q[j][:,ids]+w[take]*Q[k][:,ids]
            e=np.sum((np.sum(obs[:,:,ids]*q,axis=1)-aim)**2,axis=0)
            improve=e<score[ids]
            out[:,ids[improve]],score[ids[improve]]=q[:,improve],e[improve]
    exact=np.max(abs(np.sum(obs*out,axis=1)-aim)/aim,axis=0)<=2e-11
    if np.min(out)<-1e-15 or np.max(abs(out.sum(axis=0)-1))>5e-14 or np.max(abs(np.sum(out*r,axis=0)-1))>4e-12:
        raise ArithmeticError('Warm moment fit broke original gross count constraints')
    return out,exact
