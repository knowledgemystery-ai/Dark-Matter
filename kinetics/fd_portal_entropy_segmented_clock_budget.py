"""Certified finite eight-interval rate suppression on an unchanged FD tangent."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import eigh
from scipy.optimize import linprog

from fd_portal_entropy_finite_rank_threshold import (
    CombinedExpansion,DATE,PositivePortal,StandardModel,dense,local_path,matrix,sym,terms)


def area_certificate(H,R,width):
    E=sym(H+R.sum(axis=0))
    c=np.asarray(width)/sum(width)
    if np.max(np.linalg.eigvalsh(H))>=0. or any(np.min(np.linalg.eigvalsh(U))<-1e-12 for U in R):
        raise ArithmeticError('Unsuppressed background must contract, and each excess is positive')
    G=[]; B=[]
    e,v=np.linalg.eigh(E)
    if e[-1]<=0.:
        raise ArithmeticError('No positive unaltered direction to control')
    x=v[:,-1]
    for _ in range(60):
        G.append(np.einsum('i,kij,j->k',x,R,x)); B.append(x@E@x)
        p=linprog(c,A_ub=-np.asarray(G),b_ub=-np.asarray(B),bounds=(0.,1.),method='highs',
                  options={'dual_feasibility_tolerance':1e-9,'primal_feasibility_tolerance':1e-9})
        if not p.success:
            raise ArithmeticError('Positive filter LP failed')
        d=p.x
        residual=sym(E-np.tensordot(d,R,axes=1))
        e,v=eigh(residual)
        if e[-1]<3e-10:
            break
        x=v[:,-1]
    else:
        raise ArithmeticError('Separating direction procedure remains unresolved')
    # Weak dual bound from any nonnegative combination of explicit valid
    # directions, accounting for the unit upper bounds on all suppressions.
    lam=np.maximum(-p.ineqlin.marginals,0.)
    lb=float(lam@B-np.maximum(lam@G-c,0.).sum())
    h=np.max(np.linalg.eigvalsh(H))
    repair=max(0.,(e[-1]+2e-11)/(e[-1]-h)) if e[-1]>-2e-11 else 0.
    z=(1.-repair)*d+repair
    eigen=float(np.max(np.linalg.eigvalsh(sym(E-np.tensordot(z,R,axes=1)))))
    ub=float(c@z)
    if eigen>=0. or not 0.<lb<=ub or ub-lb>2e-8:
        raise ArithmeticError('Need feasible strict contraction and matching dual bound')
    return dict(suppression=z.tolist(),clock_area_interval=(sum(width)*np.array([lb,ub])).tolist(),
                normalized_area_certification_gap=ub-lb,
                certificate_eigenvalue=eigen,active_cuts=len(B))


def run(eos,root):
    names=('direct-expansion-096-120','entropy-short-tangent-windows','entropy-finite-gain-budget',
           'entropy-finite-rank-threshold','entropy-finite-sided-threshold','entropy-sided-clock-budget')
    sources=[(root/f'fd-portal-{k}-{DATE}.json').read_bytes() for k in names]
    A,T,B,C,S,W=map(json.loads,sources)
    ids=[hashlib.sha256(x).hexdigest() for x in sources]
    eh=hashlib.sha256(eos.read_bytes()).hexdigest()
    if (S['input_sha256']!=ids[:4] or W['input_sha256']!=[ids[4],ids[3]] or
        any(r['table_input_sha256']!=eh for r in (A,T,B,C,S))):
        raise ArithmeticError('Identical held temperature table, tangent and exact archived receipts required')
    a,b=B['window']
    K=[a,T['windows'][0]['x'][1],T['split_at_knot'],T['windows'][2]['x'][0],b]
    edges=[v for a1,b1 in zip(K[:-1],K[1:],strict=True) for v in (a1,(a1+b1)/2)]+[b]
    P=CombinedExpansion(StandardModel(eos),PositivePortal((17,44,32)),168)
    init=next(p for q in A['rows'] if q['operator']=='combined' for p in q['points'] if p[0]==a)
    path=local_path(P,init)
    Q=np.asarray(T['rebased_fractional_columns'])
    out=[]
    for (n,e,k),old,old_sides,previous in zip(((4,4e-5,3),(6,2e-5,6)),C['rows'],S['rows'],W['rows'],strict=True):
        F=dense(P,path,K,Q,n,e)
        M=F(a)
        X=sym(M.T@matrix(P,path(a))[0]@M)
        v,V=eigh(X)
        Z=V/np.sqrt(v)
        H=np.zeros((2,2)); R=np.zeros((8,2,2))
        x,w=leggauss(k)
        for i,(s,t) in enumerate(zip(edges[:-1],edges[1:],strict=True)):
            for y,z in zip((s+t)/2+(t-s)*x/2,(t-s)*w/2,strict=True):
                M=F(y)
                U=terms(P,path(y),e)
                R[i]+=z*sym(M.T@U[2]@M)
                H+=z*sym(M.T@sum(U[j] for j in (0,1,3,4))@M)
        known=[old['integrated_reference_matrix'],*old_sides['hot_then_cool_integrated_excess_gram']]
        defects=[float(np.linalg.norm(Z.T@(S0-K0)@Z,2)) for S0,K0 in
                 zip((H,R[:4].sum(axis=0),R[4:].sum(axis=0)),known,strict=True)]
        if max(defects)>7e-11:
            raise ArithmeticError('Segment integrals must match accepted whole and sided forms')
        scale=np.linalg.norm(Z.T@(H+R.sum(axis=0))@Z,2)
        J=area_certificate(Z.T@H@Z/scale,np.array([Z.T@s@Z/scale for s in R]),np.diff(edges))
        old_hot=previous['hot_then_cool_axis_costs'][0]
        ratio=np.asarray(J['clock_area_interval'])/old_hot
        out.append(dict(**J,ratio_to_two_piece_hot_only_interval=ratio.tolist(),
                        independent_reference_closure=defects))
    return dict(edges=edges,rows=out,input_sha256=ids,table_input_sha256=eh,
                scope='Finite eight intervals only; same numerical trajectory, no modified EOS, no continuum-optimal waveform, no physical stability claim.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path);p.add_argument('root',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
