"""Minimize adjacent variation with a certified finite fixed-clock cost ceiling."""
from fractions import Fraction as F
from math import inf,nextafter

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog

from fd_portal_entropy_slew_clock_exact_certificate import slopes,sym

AREA_MULTIPLIER=F(10001,10000)
CEILING=100


def frac(x):
    return F(float(x))


def quadratic(M,v):
    return sum(v[i]*M[i][j]*v[j] for i in range(2) for j in range(2))


def solve(H,R,width,reference,area_upper):
    w=list(map(frac,width)); W=sum(w)
    u=[x/W for x in w]
    t=[(a+b)/(2*W) for a,b in zip(w[:-1],w[1:],strict=True)]
    budget=frac(area_upper)*AREA_MULTIPLIER/W
    c=np.asarray(list(map(float,u)))
    n=len(c)
    X=[[frac(a) for a in row] for row in H]
    Y=[[[frac(a) for a in row] for row in p] for p in R]
    E=[[X[i][j]+sum(y[i][j] for y in Y) for j in range(2)] for i in range(2)]
    def exact_primal(d):
        z=list(map(frac,d))
        cap=max(abs(i-j)/k for i,j,k in zip(z[:-1],z[1:],t,strict=True))
        if min(z)<0 or max(z)>1 or cap>CEILING or sum(i*j for i,j in zip(z,u,strict=True))>budget:
            return None
        A=[[E[i][j]-sum(p*y[i][j] for p,y in zip(z,Y,strict=True)) for j in range(2)] for i in range(2)]
        a,b=(A[0][1]+A[1][0])/2,A[0][0]
        det=b*A[1][1]-a*a
        return (cap,det,z) if b<0 and det>0 else None
    ref=np.asarray(reference)
    anchor=exact_primal(ref)
    if anchor is None:
        raise ArithmeticError('Frozen freely segmented strict feasible witness must still fit the area budget')
    G=sym(H+np.sum(R,axis=0))
    A,P=slopes(width)
    obj=np.r_[np.zeros(n),1.]
    cut=[]; scores=[]; vec=[]
    s,V=eigh(G)
    v=V[:,-1]
    for _ in range(60):
        vec.append(v.copy())
        cut.append(np.einsum('i,kij,j->k',v,R,v))
        scores.append(v@G@v)
        lhs=np.r_[np.c_[-np.asarray(cut),np.zeros(len(cut))],
                  np.c_[A,-P],np.r_[c,0.][None,:]]
        # Use a small interior target only for a candidate; the dual below
        # reconstructs the ORIGINAL untightened exact constraints.
        rhs=np.r_[-np.asarray(scores)-2e-9,np.zeros(len(A)),float(budget)-2e-11]
        p=linprog(obj,A_ub=lhs,b_ub=rhs,bounds=[(0.,1.)]*n+[(0.,CEILING)],
                  method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        if not p.success:
            raise ArithmeticError('Finite cut problem is infeasible')
        d=p.x[:-1]
        eig,V=eigh(sym(G-np.tensordot(d,R,axes=1)))
        if eig[-1]<-5e-10: break
        v=V[:,-1]
    else:
        raise ArithmeticError('Necessary cutting-plane procedure underresolved')
    # Convex mixture toward the previous strictly feasible low-area witness.
    # No change to the numerical matrices or budget.
    for mix in (0.,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,1e-4):
        point=exact_primal(np.clip((1-mix)*d+mix*ref,0.,1.))
        if point is not None: break
    else:
        raise ArithmeticError('Exact rational strict primal verification failed')
    hi,det,z=point
    dual=list(map(frac,np.maximum(-p.ineqlin.marginals,0.)))
    l=dual[:len(cut)]
    a=dual[len(cut):-1]
    nu=dual[-1]
    Vfrac=[list(map(frac,v)) for v in vec]
    B=sum(s*quadratic(E,v) for s,v in zip(l,Vfrac,strict=True))-nu*budget
    coeff=[sum(s*quadratic(Y[i],v) for s,v in zip(l,Vfrac,strict=True))-nu*u[i] for i in range(n)]
    lim=sum(x*y for x,y in zip(a,t+t,strict=True))
    for j,x in enumerate(a):
        i=j%(n-1)
        sign=1 if j<n-1 else -1
        coeff[i]+=x*sign
        coeff[i+1]-=x*sign
    lo=B-sum(max(0,x) for x in coeff)-CEILING*max(0,lim-1)
    if not 0<lo<=hi or hi-lo>F('0.001'):
        raise ArithmeticError(('Need matching exact weak dual and strict finite primal',float(lo),float(hi)))
    return dict(slew_interval=[nextafter(float(lo),-inf),nextafter(float(hi),inf)],
                rational_primal_determinant=float(det),strict_feasible_suppression=list(map(float,z)),
                held_cost_ceiling=float(W*budget),strict_feasible_cost=float(sum(s*x for s,x in zip(w,z,strict=True))),
                reference_witness_slew=float(anchor[0]),strict_witness_mixing=mix,necessary_directions=len(cut))
