"""Independent positive stationary reference for exact archived q/E receiving charts."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, xlogy

from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_geometry_fixture import build
from one_to_two_q_first_receiving_flow_receipt import rd

GRID='f56068612c53e1f2b30df7ca89a58f78e01c63f25bb49970cf7d35b0220f261a'
D='2026-11-28'


def exact_active(k):
    # Interior positivity permits log odds. Distinct E at fixed q kills each
    # active fermion interval's difference; then distinct q kills each scalar one.
    a,b=k.ip,k.ic
    uq, qgrp=np.unique(k.qphi,return_inverse=True)
    nq=len(uq)
    cb=b*nq+qgrp
    groups=np.unique(cb)
    lo=np.full(k.nq*nq,np.inf); hi=np.full_like(lo,-np.inf)
    np.minimum.at(lo,cb,k.wc);np.maximum.at(hi,cb,k.wc)
    forced=np.unique(groups[(hi-lo)[groups]>5e-15]//nq)
    phi_slots=np.unique(a)
    fermion_slots=np.unique(b)
    if len(forced)!=len(fermion_slots) or not np.array_equal(forced,fermion_slots):
        raise ArithmeticError('Each active adjacent fermion pair needs distinct E at the same q')
    lo=np.full(k.nq,np.inf);hi=np.full(k.nq,-np.inf)
    np.minimum.at(lo,a,k.wp);np.maximum.at(hi,a,k.wp)
    if np.min((hi-lo)[phi_slots])<=5e-15:
        raise ArithmeticError('Require at least two scalar weights in each active interval')
    masks=[]
    for bins in (phi_slots,fermion_slots):
        if not np.array_equal(bins,np.arange(bins[0],bins[-1]+1)):
            raise ArithmeticError('All active pair intervals must form one chain')
        mask=np.zeros(k.nq,dtype=bool);mask[bins[0]:bins[-1]+2]=True
        masks.append(mask)
    return masks


def resolve(k,y,seed):
    p,c=exact_active(k);n=k.nq;v=k.phi_volume;w=k.chi_volume;q=k.avg_q
    if np.any(y[:n][~p]!=0.) or not np.array_equal(y[n:][~c],seed[~c]):
        raise ArithmeticError('Inactive-bin invariants must be exact')
    D=np.dot(w[c],y[n:][c])-np.dot(v[p],y[:n][p])
    D0=np.dot(w[c],seed[c])
    if abs(D-D0)>3e-12:
        raise ArithmeticError('Original conserved active difference did not reclose')
    def dist(mu):
        f=1/np.expm1(q[p]+mu);g=expit(mu-q[c])
        return f,g
    def eq(mu):
        f,g=dist(mu)
        return np.dot(w[c],g)-np.dot(v[p],f)-D
    mu=brentq(eq,0.,2.,xtol=1e-15)
    if abs(eq(mu))>2e-14:
        raise ArithmeticError('Stationary chemical potential must close active difference')
    f,g=dist(mu); a=y[:n][p];b=y[n:][c];r=seed[c]
    z=y.copy();z[:n][p]=f;z[n:][c]=g
    event,gross,blocked=k.event(z)
    bal=float(np.max(abs(event)/np.maximum(gross,1e-100)))
    if bal>2e-12 or blocked.any():
        raise ArithmeticError('Every admitted common event must balance at the candidate')
    def log_occupation_odds(a):
        inv=np.zeros_like(a)
        np.divide(1.,a,out=inv,where=a>1e-300)
        return np.log1p(inv)
    def free(a,b):
        return (np.dot(v[p],q[p]*a-np.log1p(a)-a*log_occupation_odds(a))
                +np.dot(w[c],q[c]*b+xlogy(b,b)+xlogy(1-b,1-b)))
    def rel(a,b):
        d=a*(log_occupation_odds(f)-log_occupation_odds(a))+np.log1p(f)-np.log1p(a)
        return np.dot(v[p],d)+np.dot(w[c],xlogy(b,b/g)+xlogy(1-b,(1-b)/(1-g)))
    F=free(f,g);start=free(np.zeros_like(f),r)-F;gap=free(a,b)-F
    residual=max(abs(rel(a,b)-gap),abs(rel(np.zeros_like(f),r)+mu*(D0-D)-start))
    if residual>4e-13 or not 0<gap<start:
        raise ArithmeticError(('Independent relative entropy gap did not close',residual,D0-D,gap,rel(a,b),start,rel(np.zeros_like(f),r),eq(mu)))
    lo,hi=k.edges[:-1],k.edges[1:]
    share=np.maximum(np.minimum(.003,hi)**3-lo**3,0)/(hi**3-lo**3)
    fCold=float(np.dot(v[p]*f,share[p])); aCold=float(np.dot(v[p]*a,share[p]))
    return dict(chemical_potential_donor=mu,chemical_potential_scalar=-mu,
        active_scalar_shell_range=np.flatnonzero(p)[[0,-1]].tolist(),active_donor_shell_range=np.flatnonzero(c)[[0,-1]].tolist(),
        event_balance_relative_gross_max=bal,stationary_generated_N=float(np.dot(v[p],f)),
        archived_generated_N=float(np.dot(v[p],a)),stationary_cold_q003_N=fCold,
        archived_cold_q003_N=aCold,archived_to_stationary_cold_N=aCold/fCold,
        stationary_mean_q=float(np.dot(v[p]*f,q[p])/np.dot(v[p],f)),
        initial_free_energy_gap=float(start),late_free_energy_gap=float(gap),
        fractional_gap_dissipated=float(1-gap/start),independent_free_energy_gap_error=float(residual), archived_active_invariant_drift=float(D-D0))


def run(results):
    r,_=rd(results/f'one-to-two-q-first-receiving-flow-{D}.json',GRID)
    rows=[]
    for case in r['charts']:
        n=case['receiving_shells']
        k=build(2) if n==180 else build(2,receiving_n=n)
        stem=f'q-and-angle-late-traces-{D}/qE2-16000' if n==180 else f'q-first-receiving-flow-{D}/s{n}-n16000'
        v,h=rd(results/(stem+'.json.gz'),case['clocks'][-1]['raw_sha256'])
        trace=v['flow'];y=np.asarray(trace['terminal_state'])
        if (trace['tGamma'],trace['seed'],trace['n_steps'])!=(.02,.99,16000):
            raise ArithmeticError('Use the exact admitted ξ=.99 endpoint')
        rows.append(dict(receiving_shells=n,positive_events=len(k.qphi),archive_sha256=h,
                         **resolve(k,y,daughter_seed(k,.99))))
    return dict(scope='Unique interior stationary solution of active fixed-bath ODE at its number invariant only; no boundary uniqueness, asymptotic access or cosmology.',
                exact_receiving_receipt=GRID,cases=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
