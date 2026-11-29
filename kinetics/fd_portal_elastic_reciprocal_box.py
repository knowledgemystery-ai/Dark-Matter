"""Pair-symmetric rate factors for a held discretized elastic perturbation."""
import json
from hashlib import sha256
import numpy as np


def load_witness(file,scale):
    if not np.isfinite(scale) or abs(scale)>.01:
        raise ValueError("This named stress only permits an absolute rate strength <= 1%")
    raw=file.read_bytes()
    info=json.loads(raw)
    edges=np.asarray(info['edges'],dtype=float)
    if not np.isfinite(edges).all() or len(edges)<3 or edges[0]!=0 or edges[-1]!=64. or np.any(np.diff(edges)<=0):
        raise ValueError("Expected ordered, finite retained bin edges")
    n=len(edges)-1
    c=np.asarray(info['witness'],dtype=float)
    if c.shape!=(3*n*n,) or not np.isfinite(c).all() or np.max(abs(c))>1.000000000001:
        raise ValueError("Invalid normalized elastic box witness")
    c=c.reshape((3,n,n))
    return edges,(1+scale*c),sha256(raw).hexdigest()


def elastic_factors(q,edges,table):
    """Identical multiplication for both directions of each event pair."""
    k=np.clip(np.searchsorted(edges,q,side='right')-1,0,len(edges)-2)
    a=k[:,:,None]
    b=k[:,None,:]
    return table[np.minimum(a,b),np.maximum(a,b)]
