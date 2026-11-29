"""Positive elastic incidence that preserves the momentum-cell equilibrium."""
import numpy as np

from fd_portal_pair_projection_core import project


def compress_elastic(E,W,pivots,temperature,balanced):
    """Directed incoming/outgoing incidence; balanced mode projects mobility."""
    keep,idx,w=project(E,pivots)
    n=len(pivots)
    event_keep=keep[:,:,None]&keep[:,None,:]
    net=W if not balanced else np.sqrt(W)*np.sqrt(W.swapaxes(-1,-2))
    raw=np.zeros(n*n)
    for i,c in zip(idx,w,strict=True):
        for j,d in zip(idx,w,strict=True):
            address=i[:,:,None]*n+j[:,None,:]
            weight=net*c[:,:,None]*d[:,None,:]*event_keep
            raw+=np.bincount(address.ravel(),weights=weight.ravel(),minlength=n*n)
    raw=raw.reshape(n,n)
    if balanced:
        raw=(raw+raw.T)/2
        raw*=np.exp((pivots[:,None]-pivots[None,:])/(2*temperature))
    return raw


def elastic_rhs(M,f):
    z=(1-f)*(M.T@f)-f*(M@(1-f))
    return z


def elastic_jacobian(M,f,v):
    u=1-f
    return -v*(M.T@f)+u*(M.T@v)-v*(M@u)+f*(M@v)


def entropy(M,f,pivots,T):
    """Directed affinity ledger for kinetic equilibrium at the visible temperature."""
    a=np.log(f)-np.log1p(-f)+pivots/T
    flux=M*f[:,None]*(1-f)[None,:]
    pairs=(flux-flux.T)*(a[:,None]-a[None,:])/2
    direct=-elastic_rhs(M,f)@a
    return direct,float(pairs.sum()),float(pairs.min()),float(flux.sum())
