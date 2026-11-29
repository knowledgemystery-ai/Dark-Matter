"""Pair-symmetric rate factors for a held discretized elastic perturbation."""
import json
from hashlib import sha256
import numpy as np


def load_witness(file,scale,*,include_basis=False):
    if not np.isfinite(scale) or abs(scale)>.01:
        raise ValueError("This named stress only permits an absolute rate strength <= 1%")
    raw=file.read_bytes()
    info=json.loads(raw)
    edges=np.asarray(info['edges'],dtype=float)
    if not np.isfinite(edges).all() or len(edges)<3 or edges[0]!=0 or edges[-1]!=64. or np.any(np.diff(edges)<=0):
        raise ValueError("Expected ordered, finite retained bin edges")
    basis=info.get('basis','bins')
    if basis not in ("bins","bilinear"):
        raise ValueError("Expected an approved reciprocal basis")
    n=len(edges) if basis=="bilinear" else len(edges)-1
    c=np.asarray(info['witness'],dtype=float)
    if c.shape!=(3*n*n,) or not np.isfinite(c).all() or np.max(abs(c))>1.000000000001:
        raise ValueError("Invalid normalized elastic box witness")
    c=c.reshape((3,n,n))
    result=edges,(1+scale*c),sha256(raw).hexdigest()
    return (*result,basis) if include_basis else result


def elastic_factors(q,edges,table,basis="bins"):
    """Identical multiplication for both directions of each event pair."""
    if basis=="bilinear":
        lower=np.minimum(q[:,:,None],q[:,None,:])
        upper=np.maximum(q[:,:,None],q[:,None,:])
        def get(r):
            r=np.clip(r,edges[0],edges[-1])
            i=np.clip(np.searchsorted(edges,r,side='right')-1,0,len(edges)-2)
            return i,(r-edges[i])/(edges[i+1]-edges[i])
        a,u=get(lower); b,v=get(upper)
        c=np.zeros_like(lower)
        for k,f in ((a,1-u),(a+1,u)):
            for l,g in ((b,1-v),(b+1,v)):
                c+=f*g*table[np.minimum(k,l),np.maximum(k,l)]
        return c
    if basis!="bins":
        raise ValueError("Unknown reciprocal basis")
    k=np.clip(np.searchsorted(edges,q,side='right')-1,0,len(edges)-2)
    a=k[:,:,None]
    b=k[:,None,:]
    return table[np.minimum(a,b),np.maximum(a,b)]
