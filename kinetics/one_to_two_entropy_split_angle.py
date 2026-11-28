"""Only the boosted decay-angle quadrature changes; no interpolation/geometry gate waived."""
import argparse
import json
import math
import numpy as np
from scipy.special import expit, roots_legendre

from one_to_two_entropy_event_trial import EntropyEventTrial, model
from one_to_two_entropy_event_capacity_limiter import run as advance

CUTS=(0.,2**-12,2**-10,2**-8,2**-6,2**-4,2**-2,1.)
BASE_ORDERS=(12,12,12,12,16,20,36)


def quadrature(refine):
    x=[];w=[]
    for p,q,n in zip(CUTS[:-1],CUTS[1:],BASE_ORDERS,strict=True):
        a,b=roots_legendre(n*refine)
        x.extend(2*((q+p)+(q-p)*a)/2-1)
        w.extend((q-p)*b) # stock mu weights, i.e. twice dz
    return np.asarray(x),np.asarray(w)


def reset(k,mu,wm):
    pn,pw=roots_legendre(240)
    P=(13*(pn+1))[:,None]
    E=np.sqrt(P*P+k.M1_T*k.M1_T)
    v=(E+P*mu[None,:])/2
    z=E-v
    k.qphi=v.ravel();k.qchi=z.ravel()
    k.parentE=np.broadcast_to(E,v.shape).ravel()
    k.parent_fermi=np.broadcast_to(expit(-E),v.shape).ravel()
    k.rateprefactor=(4/(2*math.pi**2)*np.broadcast_to(
        P**2*(13*pw)[:,None]*(k.M1_T/E)*(wm[None,:]/2),v.shape)).ravel()
    k.ip,k.wp=k._interp_weights(k.qphi)
    k.ic,k.wc=k._interp_weights(k.qchi)
    return k


def geom(k):
    r=k.rateprefactor*k.parent_fermi
    return dict(total_event_nodes=len(k.qphi),minimum_scalar_q=float(k.qphi.min()),
                hot_cold_descriptors=[dict(cut=x,events=int((k.qphi<x).sum()),
                    positive_parent_gross_weight=float(np.sum(r[k.qphi<x]))) for x in (.001,.003,.01,.1)],
                max_kinematic_parent_error=float(np.max(abs(k.qphi+k.qchi-k.parentE))))


def run(refine,steps=None):
    baseline=model(2)
    rebuilt=reset(model(2),*roots_legendre(120))
    for f in ('qphi','qchi','parentE','parent_fermi','rateprefactor','ip','ic','wp','wc'):
        if not np.array_equal(getattr(baseline,f),getattr(rebuilt,f)):
            raise ArithmeticError('Stock angular input must exactly reproduce: '+f)
    mu,w=quadrature(refine)
    if (not np.all(np.diff(mu)>0) or abs(sum(w)-2)>5e-15 or
        abs(np.dot(w,mu))>5e-15 or abs(np.dot(w,mu**2)-2/3)>5e-15):
        raise ArithmeticError('Composite angle normalization or first two moments failed')
    k=reset(model(2),mu,w)
    gate=k.gate()
    out=dict(scope='Only angle quadrature rule varied at fixed 180 daughter/240 parent.',
             z_angle_cuts=list(CUTS),orders=[n*refine for n in BASE_ORDERS],baseline=geom(baseline),
             split=geom(k),static_gate=gate)
    if steps is not None:out.update(finite_flow=advance(2,.99,steps,age=.01,kernel_override=k))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('refine',type=int,choices=(1,2));p.add_argument('--steps',type=int,choices=(4000,8000))
    a=p.parse_args()
    print(json.dumps(run(a.refine,a.steps),indent=2,allow_nan=False))
