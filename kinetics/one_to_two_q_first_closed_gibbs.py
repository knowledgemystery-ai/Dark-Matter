"""Tripartite interior entropy maximum at the closed collisional invariants."""
import argparse
import json

import numpy as np
from scipy.optimize import root
from scipy.special import expit, xlogy

from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_live_parent import Closed, deposit


def fit(nparent):
    k=build(2);A=Closed(k,nparent);n=k.nq
    y=A.seed();p,f,a=np.split(y,[n,2*n])
    masks=[deposit(h,np.ones_like(k.parentE))>0. for h in (A.ss,A.ks,A.ps)]
    shapes=[k.avg_q[masks[0]],k.avg_q[masks[1]],A.en[masks[2]]]
    w=[k.phi_volume[masks[0]],k.chi_volume[masks[1]],A.volume[masks[2]]]
    ini=[v[m] for v,m in zip((p,f,a),masks,strict=True)]
    def invariants(states):
        N=[np.dot(u,v) for u,v in zip(w,states,strict=True)]
        E=sum(np.dot(u*q,v) for u,q,v in zip(w,shapes,states,strict=True))
        return np.array([N[0]+N[2],N[1]+N[2],E])
    target=invariants(ini)
    def state(x):
        beta,eta=np.exp(x[:2]);c=x[2]
        q0,q1,ep=shapes
        ang=np.minimum(beta*q0+eta,700.)
        return [1/np.expm1(ang),expit(c-beta*q1),expit(c-eta-beta*ep)]
    def fun(x):
        return invariants(state(x))/target-1.
    xs=[]
    for t in ([1.,.2,.3],[.7,.5,.6],[1.3,.1,.6]):
        init=np.r_[np.log(t[:2]),t[2]]
        c=root(fun,init,tol=2e-11)
        if not c.success or max(abs(fun(c.x)))>3e-13:
            raise ArithmeticError('Independent closed constrained root failed')
        xs.append(c.x)
    rigor=float(np.max(np.abs(np.asarray(xs)-xs[0])))
    if rigor>2e-10:
        raise ArithmeticError('Root convergence from separated seeds required')
    eq=state(xs[0]);z=y.copy()
    for dst,mask,x in zip(np.split(z,[n,2*n]),masks,eq,strict=True):
        dst[mask]=x
    v,g,blocked=A.event(z)
    e=float(np.max(abs(v)/np.maximum(g,1e-100)))
    if e>2e-13 or blocked.any():
        raise ArithmeticError('Independent exact event-by-event stationary check failed')
    def entropy(state):
        s,c,x=state
        inv=np.zeros_like(s);np.divide(1.,s,out=inv,where=s>1e-300)
        b=np.log1p(s)+s*np.log1p(inv)
        def F(p):return -xlogy(p,p)-xlogy(1-p,1-p)
        return float(np.dot(w[0],b)+np.dot(w[1],F(c))+np.dot(w[2],F(x)))
    delta=entropy(eq)-entropy(ini)
    if not delta>0:
        raise ArithmeticError('Unique constrained Gibbs entropy cannot be lower than initial state')
    B=eq[0];Bmass=w[0]*B
    lo,hi=k.edges[:-1],k.edges[1:]
    cdf=np.maximum(np.minimum(.003,hi)**3-lo**3,0)/(hi**3-lo**3)
    beta,eta=np.exp(xs[0][:2]);c=xs[0][2]
    if max(beta*shapes[0]+eta)>=700.:
        raise ArithmeticError("Equilibrium must lie on the unguarded physical occupation formula")
    return dict(parent_shells=nparent,active_shell_count=[int(p.sum()) for p in masks],
                temperature_over_initial=1./beta,mu_scalar_over_finalT=-eta,mu_donor_over_finalT=c,
                mu_parent_over_finalT=c-eta,independent_root_delta=rigor,
                relative_invariant_error=float(max(abs(fun(xs[0])))),event_stationary_gross_error=e,
                increasing_entropy_gap=delta,stationary_N_scalar=float(Bmass.sum()),
                stationary_N_below_q003=float(np.dot(Bmass,cdf[masks[0]])),
                stationary_scalar_mean_q=float(np.dot(Bmass,shapes[0])/Bmass.sum()))


def run():
    return dict(scope='Strict entropy maximum on the active constraints of the closed finite Minkowski fixture. No boundary stationary state, dynamical accessibility or physical equilibrium inferred.',
                comparison=[fit(i) for i in (144,216)])


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
