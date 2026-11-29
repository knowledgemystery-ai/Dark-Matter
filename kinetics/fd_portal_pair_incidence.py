"""Positive incidence compression for repeated evaluation of receiving-cell pair rates."""
import numpy as np

from fd_portal_pair_projection_core import project


def compress(pivots, ea, eb, forward, inverse):
    """Symmetric incidence matrices; diagonal subevents count twice."""
    k0,i,w=project(ea,pivots)
    k1,j,v=project(eb,pivots)
    n=len(pivots)
    p=ea+eb
    z=np.zeros((4,n*n))
    for ii,wi in zip(i,w,strict=True):
        for jj,wj in zip(j,v,strict=True):
            primary=n*ii+jj
            a=wi*wj*(k0&k1)
            for target, weight in zip(z,(forward, inverse, forward*p, inverse*p),strict=True):
                target+=np.bincount(primary,weights=a*weight,minlength=n*n)
    z=z.reshape((4,n,n))
    return z+z.swapaxes(1,2)


def rates(measure, f, pivots, volumes):
    F,R,Fp,Rp=measure
    u=1-f
    A=F@u/volumes
    B=R@f/volumes
    gain=u*A*volumes
    loss=f*B*volumes
    local=np.array([pivots@gain,pivots@loss])
    physical=np.array([u@(Fp@u), f@(Rp@f)])/2
    return gain,loss,local,physical,A,B


def response(measure, f, v, volumes):
    """Exact linear and quadratic source response, normalized per cell volume."""
    F,R,*_=measure
    u=1-f
    Fu=F@u
    Rf=R@f
    Fv=F@v
    Rv=R@v
    base=u*Fu-f*Rf
    linear=-v*(Fu+Rf)-u*Fv-f*Rv
    quad=v*(Fv-Rv)
    return base/volumes,linear/volumes,quad/volumes
