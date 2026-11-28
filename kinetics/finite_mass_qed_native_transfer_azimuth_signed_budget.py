"""Propagate the positive azimuth bound into explicit signed ledger intervals."""
from fractions import Fraction as F
from math import inf,nextafter


def signed_budget(values, signs, relative):
    """Input finite observed magnitudes, signs, and exact positive relative bound.

    If every positive observed x differs from its exact nonnegative y by at
    most relative*y, each y lies between x/(1+relative) and x/(1-relative).
    This only propagates angular discretization; no floating arithmetic
    claim is made about the original observed inputs.
    """
    v,s=list(values),list(signs)
    if not v or len(v)!=len(s) or any(k not in (-1,1) for k in s):
        raise ValueError('Require a prescribed sign for each known magnitude')
    z=[F(x) for x in v]
    eps=F(relative)
    if min(z)<0 or not 0<=eps<1:
        raise ValueError('Require nonnegative moments and a relative envelope below one')
    p=sum(x for x,k in zip(z,s,strict=True) if k==1)
    q=sum(x for x,k in zip(z,s,strict=True) if k==-1)
    lo,hi=p/(1+eps)-q/(1-eps),p/(1-eps)-q/(1+eps)
    scale=min(abs(lo),abs(hi)) if not lo<=0<=hi else None
    midpoint=p-q
    absolute=max(abs(lo-midpoint),abs(hi-midpoint))
    def outward(x):
        return nextafter(float(x),inf)
    return {'estimate':float(midpoint),'azimuth_only_interval':[nextafter(float(lo),-inf),outward(hi)],
            'upper_absolute_error':outward(absolute),
            'upper_relative_error_to_exact_signed_value':None if scale is None else outward(absolute/scale),
            'sign_from_bound':int(lo>0)-int(hi<0)}
