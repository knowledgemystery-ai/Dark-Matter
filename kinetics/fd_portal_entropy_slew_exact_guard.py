"""Exact-rational weak dual and strict two-dimensional primal guards."""
from fractions import Fraction as F
from math import inf,nextafter


def val(x):
    return F(float(x))


def intervals(H,R,width,v,directions,lam,mu,cap):
    # Exact rationals represent the committed binary64 numerical inputs,
    # not the unknown true continuum-integrated matrices.
    w=list(map(val,width))
    span=sum(w)
    content=[val(x) for x in v]
    f=[(a+b)/(2*span)*val(cap) for a,b in zip(w[:-1],w[1:],strict=True)]
    if min(content)<0 or max(content)>1 or any(abs(y-x)>z for x,y,z in zip(content[:-1],content[1:],f,strict=True)):
        raise ArithmeticError('Rounded candidate violates exact held finite-difference bounds')
    H=[[val(a) for a in row] for row in H]
    R=[[[val(a) for a in row] for row in M] for M in R]
    E=[[H[i][j]+sum(r[i][j] for r in R) for j in range(2)] for i in range(2)]
    Q=[[E[i][j]-sum(q*r[i][j] for q,r in zip(content,R,strict=True)) for j in range(2)] for i in range(2)]
    off=(Q[1][0]+Q[0][1])/2
    determinant=Q[0][0]*Q[1][1]-off*off
    if not Q[0][0]<0 or determinant<=0:
        raise ArithmeticError('Exact-rational held 2x2 Sylvester gate did not close')
    n=len(w)
    c=[0]*n
    base=F(0)
    def form(M,x):
        return sum(x[i]*M[i][j]*x[j] for i in range(2) for j in range(2))
    for u,weight in zip(directions,map(val,lam),strict=True):
        if weight<0:
            raise ArithmeticError('Explicit nonnegative constraint multiplier required')
        x=list(map(val,u))
        base+=weight*form(E,x)
        for i,m in enumerate(R):
            c[i]+=weight*form(m,x)
    f2=f+f
    for j,(s,b) in enumerate(zip(map(val,mu),f2,strict=True)):
        if s<0:
            raise ArithmeticError('Explicit nonnegative slew dual multipliers required')
        base-=s*b
        k=j%(n-1)
        sign=1 if j<n-1 else -1
        c[k]+=s*sign
        c[k+1]-=s*sign
    bound_lo=(base-sum(max(0,q-u/span) for q,u in zip(c,w,strict=True)))*span
    bound_hi=sum(u*d for u,d in zip(w,content,strict=True))
    if not 0<bound_lo<=bound_hi:
        raise ArithmeticError('Held finite-dimensional rational interval is invalid')
    return dict(exact_binary_input_clock_interval=[nextafter(float(bound_lo),-inf),nextafter(float(bound_hi),inf)],
                normalized_interval_width=float((bound_hi-bound_lo)/span),
                rational_primal_determinant=float(determinant),rational_max_first_diagonal=float(Q[0][0]))
