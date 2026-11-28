"""Finite-time populated-daughter sensitivity of the original fixed-bath decay model."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit, roots_legendre, zeta

import one_to_two_fixed_bath as stock

STOCK='66f40d60fbfcc545ad45f2f783fa190154798dde9832556884ad837db45eb912'
GRIDS=((100,140,72),(150,180,96),(180,240,120))
XIS=(0.,.8,.95,.99,1.)
TIMES=(0.,.0001,.001,.003,.01,.02,.03,.045,.06)
SEED_NODES=32


def daughter_seed(k,xi,order=SEED_NODES):
    if not 0<=xi<=1:
        raise ValueError('Seed ratio must be in [0,1]')
    if xi==0: return np.zeros(k.nq)
    node,weight=roots_legendre(order)
    a,b=k.edges[:-1],k.edges[1:]
    y=(a[:,None]+b[:,None])/2+(b[:,None]-a[:,None])*node/2
    q=y**2*(b[:,None]-a[:,None])/2*weight
    f=np.sum(q*expit(-y/xi),axis=1)/np.sum(q,axis=1)
    if np.min(f)<0 or np.max(f)>.5:
        raise ArithmeticError('Projected thermal fermion seed outside analytic bounds')
    target=3*zeta(3)/math.pi**2*xi**3  # four massless internal states
    if abs(np.dot(k.chi_volume,f)/target-1)>1e-10:
        raise ArithmeticError('Finite grid seed failed independently integrated massless FD number')
    return f


def kernel(grid):
    if sha256(Path(stock.__file__).read_bytes()).hexdigest()!=STOCK:
        raise ArithmeticError('Use the exact untouched main fixed-bath source')
    k=stock.FlatThermalDecay(*GRIDS[grid])
    balance,energy=k.detailed_balance_error()
    if balance>=1e-10 or energy>=1e-12:
        raise ArithmeticError('Original exact event thermal identity or energy failed')
    return k


def solve(k,xi,stimulated,tight=False):
    v=0.25 if tight else 1.
    fc0=daughter_seed(k,xi)
    if np.max(abs(fc0-daughter_seed(k,xi,2*SEED_NODES)))>2e-14:
        raise ArithmeticError('Independent seed projection quadrature did not close')
    y0=np.r_[np.zeros(k.nq),fc0]
    initial_rhs=k.rhs(0.,y0,True)
    if np.min(initial_rhs[:k.nq])<-1e-14 or not np.array_equal(initial_rhs,k.rhs(0.,y0,False)):
        raise ArithmeticError('Empty boson seed must have identical ordinary/stimulated derivatives')
    sol=solve_ivp(lambda t,y:k.rhs(t,y,stimulated),(0.,TIMES[-1]),y0,t_eval=TIMES,
                  method='BDF',max_step=.0003*math.sqrt(v),rtol=2e-7*v,atol=1e-12*v)
    if not sol.success or list(sol.t)!=list(TIMES):
        raise ArithmeticError('Original prescribed-time BDF evolution unfinished: '+sol.message)
    rows=[]
    lo,hi=k.edges[:-1],k.edges[1:]
    cold=(np.maximum(np.minimum(hi,.1)**3-lo**3,0)/(hi**3-lo**3))
    for t,y in zip(sol.t,sol.y.T,strict=True):
        if not np.isfinite(y).all():
            raise ArithmeticError('Nonfinite full state')
        fp,fc=y[:k.nq],y[k.nq:]
        d=fp*k.phi_volume
        n=float(np.sum(d)); nd=float(np.dot(fc-fc0,k.chi_volume))
        if abs(n-nd)>2e-7*max(abs(n),1e-10) or np.min(y)<-1e-8 or np.max(fc)>1.00001:
            raise ArithmeticError(('Seeded daughter increment invariant or quantum capacity failed',xi,t,n,nd))
        cold_n=float(np.dot(d,cold))
        q1=float(np.dot(d,k.avg_q))
        rate=float(np.dot(k.rhs(t,y,stimulated)[:k.nq],k.phi_volume))
        rows.append(dict(time=float(t),n_generated=n,n_daughter_increment=nd,absolute_pair_defect=abs(n-nd),
                         n_below_q_0p1=cold_n,mean_q=q1/n if n>0 else None,net_number_rate=rate,
                         peak_boson=float(np.max(fp)),max_fermion=float(np.max(fc))))
    return dict(xi=xi,stimulated=stimulated,tight=tight,seeded_daughter_number=float(np.dot(fc0,k.chi_volume)),
                nfev=sol.nfev,times=rows,
                terminal_bose_occupation=sol.y[:k.nq,-1].tolist(),
                terminal_daughter_occupation=sol.y[k.nq:,-1].tolist())


def one(grid,which,tight=False):
    k=kernel(grid)
    xi=XIS[which]
    return dict(scope='Original Minkowski fixed mother bath, massless products at M/T=0.1. Finite time, no cosmological yield.',
                grid_index=grid,grid=list(GRIDS[grid]),source_sha256=STOCK,
                q_edges=k.edges.tolist(), cases=[solve(k,xi,True,tight),solve(k,xi,False,tight)])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('grid',type=int,choices=range(len(GRIDS)))
    p.add_argument('seed',type=int,choices=range(len(XIS)))
    p.add_argument('--tight',action='store_true')
    a=p.parse_args()
    print(json.dumps(one(a.grid,a.seed,a.tight),indent=2,allow_nan=False))
