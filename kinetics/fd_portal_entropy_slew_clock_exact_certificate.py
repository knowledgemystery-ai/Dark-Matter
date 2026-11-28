"""Two-sided finite LP bounds with a separate neighbor-difference dual block."""

import numpy as np
from scipy.linalg import eigh
from scipy.optimize import linprog

from fd_portal_entropy_slew_exact_guard import intervals

CAPS=(0.,.25,1.,4.,16.)


def sym(a):
    return (a+a.T)/2


def slopes(width):
    f=np.asarray(width)
    if f.ndim!=1 or len(f)<2 or np.any(f<=0):
        raise ValueError('Need ordered positive clock intervals')
    D=np.diff(np.eye(len(f)),axis=0)
    t=(f[:-1]+f[1:])/(2*sum(f))
    return np.r_[D,-D],np.r_[t,t]


def solve(H,R,width,cap):
    if cap<0 or np.max(eigh(H,eigvals_only=True))>=0 or any(min(eigh(Q,eigvals_only=True))<-1e-12 for Q in R):
        raise ArithmeticError('Require negative reference, positive excess, and nonnegative slew cap')
    c=np.asarray(width)/sum(width)
    A,p=slopes(width)
    b=cap*p
    E=sym(H+np.sum(R,axis=0))
    e,v=eigh(E)
    if e[-1]<=0:
        raise ArithmeticError('Requires an uncontrolled positive direction')
    x=v[:,-1]
    G=[];B=[];directions=[]
    for _ in range(60):
        directions.append(x.copy())
        G.append(np.einsum('i,kij,j->k',x,R,x))
        B.append(x@E@x)
        z=linprog(c,A_ub=np.r_[-np.asarray(G),A],b_ub=np.r_[-np.asarray(B),b],bounds=(0.,1.),
                  method='highs',options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        if not z.success:
            raise ArithmeticError('Slew-constrained LP failed')
        d=z.x
        e,v=eigh(sym(E-np.tensordot(d,R,axes=1)))
        if e[-1]<3e-10:
            break
        x=v[:,-1]
    else:
        raise ArithmeticError('Slew-constrained PSD gate remains unresolved')
    lam,mu=np.split(np.maximum(-z.ineqlin.marginals,0.),[len(B)])
    lb=float(lam@B-mu@b-np.maximum(lam@G-mu@A-c,0.).sum())
    base=max(eigh(H,eigvals_only=True))
    mixing=max(0.,(e[-1]+2e-11)/(e[-1]-base)) if e[-1]>-2e-11 else 0.
    # Mixing toward the feasible constant-one ray can only decrease
    # all neighbor differences. Widen if the LP used tiny slope slacks.
    if cap==0:
        d=np.repeat(max(d),len(d))
    elif np.any(A@d>b):
        mixing=max(mixing,1.-min(b[np.where(A@d>b)]/(A@d)[np.where(A@d>b)])+1e-12)
    mixing=max(mixing,1e-11)
    v=(1.-mixing)*d+mixing
    upper=float(c@v)
    q=float(max(eigh(sym(E-np.tensordot(v,R,axes=1)),eigvals_only=True)))
    if min(v)<0 or max(v)>1 or max(A@v-b)>3e-15 or q>=0 or not 0<lb<=upper or upper-lb>2e-8:
        raise ArithmeticError(('Require strict feasible suppression, neighbor cap and matching weak dual',cap,q,lb,upper))
    exact=intervals(H,R,width,v,directions,lam,mu,cap)
    if exact['normalized_interval_width']>2e-8:
        raise ArithmeticError('Exact binary-input bracket remains too wide')
    return dict(normalized_midpoint_slew_cap=cap,**exact,strict_feasible_suppression=v.tolist(),
                clock_area_interval=(sum(width)*np.array([lb,upper])).tolist(),
                normalized_certification_gap=upper-lb,contraction_eigenvalue=q,
                active_necessary_directions=len(B))
