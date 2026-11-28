"""Uniform infinitesimal scalar direction at a thermal-seeded daughter, not a vacuum Jacobian."""
import json

import numpy as np
from scipy.special import expit

from one_to_two_entropy_split_angle import model, quadrature, reset
from one_to_two_entropy_event_trial import pair_logits
from one_to_two_partial_burst_control import daughter_seed


def observe(k):
    n=k.nq
    seed=daughter_seed(k,.99)
    c,_=pair_logits(seed,k.ic,k.wc,False)
    exact=expit(-k.qchi/.99)
    E=k.parentE
    a=k.parent_fermi
    d=k.rateprefactor*(a-c)
    ca=(k.qphi < (1-.99)*E)
    active=(abs(a-exact)>1e-15)
    if np.any(((a>exact)!=ca)&active):
        raise ArithmeticError('True event temperature threshold failed')
    def deposit(r):
        l=np.bincount(k.ip,weights=(1-k.wp)*r,minlength=n)
        h=np.bincount(k.ip+1,weights=k.wp*r,minlength=n)
        return (l+h)/k.phi_volume
    measure=deposit(d)
    x=np.r_[np.zeros(n),seed]
    xx=np.r_[np.full(n,2**-12),seed]
    by_rate=(k.rhs(0.,xx)[:n]-k.rhs(0.,x)[:n])*4096
    scale=max(float(np.max(abs(measure))),1e-100)
    rel=float(np.max(abs(by_rate-measure)))/scale
    if rel>2e-9:
        raise ArithmeticError('Uniform scalar direction must independently reproduce the exact derivative')
    i=int(np.argmax(measure))
    return dict(counts=len(E),peak_gain_per_occupation=float(measure[i]),peak_q=float(k.avg_q[i]),
                max_normalized_reclosure=rel,positive_scalar_slope_weight=float(np.sum(k.phi_volume*np.maximum(measure,0))),
                negative_scalar_slope_weight=float(np.sum(k.phi_volume*np.minimum(measure,0))),
                donor_reconstruction_max_abs_error=float(np.max(abs(c-exact))),
                angular_gross_positive_slope=float(np.sum(d[d>0])))


if __name__=='__main__':
    y=[model(2),*[reset(model(2),*quadrature(i)) for i in (1,2)]]
    print(json.dumps(dict(scope='Derivative only along a uniform scalar ray at zero scalar and fixed ξ=.99 FD daughter. No differentiability or live-evolution claim.',
                          grids=list(map(observe,y))),indent=2,allow_nan=False))
