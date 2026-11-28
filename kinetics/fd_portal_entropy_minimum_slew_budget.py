"""Neighbor variation constraints on finite previously verified FD controls."""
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


from fd_portal_entropy_minimum_slew_certificate import solve,AREA_MULTIPLIER

def integrate(eos,root,settings=None):
    names=('direct-expansion-096-120','entropy-short-tangent-windows','entropy-finite-gain-budget',
           'entropy-finite-rank-threshold','entropy-finite-sided-threshold','entropy-sided-clock-budget')
    sources=[(root/f'fd-portal-{k}-{DATE}.json').read_bytes() for k in names]
    A,T,B,C,S,W=map(json.loads,sources)
    free_raw=(root/f"fd-portal-entropy-segmented-clock-budget-{DATE}.json").read_bytes()
    free=json.loads(free_raw)
    if free["input_sha256"]!=[hashlib.sha256(x).hexdigest() for x in sources]:
        raise ArithmeticError("Expected previously certified unrestricted segment input")
    ids=[hashlib.sha256(x).hexdigest() for x in sources]
    eh=hashlib.sha256(eos.read_bytes()).hexdigest()
    if (S['input_sha256']!=ids[:4] or W['input_sha256']!=[ids[4],ids[3]] or
        any(r['table_input_sha256']!=eh for r in (A,T,B,C,S))):
        raise ArithmeticError('Identical held temperature table, tangent and exact archived receipts required')
    a,b=B['window']
    K=[a,T['windows'][0]['x'][1],T['split_at_knot'],T['windows'][2]['x'][0],b]
    edges=[v for a1,b1 in zip(K[:-1],K[1:],strict=True) for v in (a1,(a1+b1)/2)]+[b]
    if free['edges']!=edges or free['table_input_sha256']!=eh:
        raise ArithmeticError('Exactly the same eight observed control intervals are required')
    P=CombinedExpansion(StandardModel(eos),PositivePortal((17,44,32)),168)
    init=next(p for q in A['rows'] if q['operator']=='combined' for p in q['points'] if p[0]==a)
    path=local_path(P,init)
    Q=np.asarray(T['rebased_fractional_columns'])
    out=[]
    if settings is None:
        settings=[(0,4,4e-5,3),(1,6,2e-5,6)]
    for i0,n,e,k in settings:
        old=C['rows'][i0]
        old_sides=S['rows'][i0]
        unrestricted=free['rows'][i0]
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
        U=Z.T@H@Z/scale
        V=np.array([Z.T@s@Z/scale for s in R])
        widths=np.diff(edges)
        previous_upper=unrestricted['clock_area_interval'][1]
        out.append(dict(normalized_reference_form=U.tolist(),normalized_interval_excess_forms=V.tolist(),
                        exact_binary_widths=widths.tolist(),strict_free_reference_suppression=unrestricted['suppression'],
                        independently_reclosed_reference_components=defects,
                        unrestricted_area_interval=unrestricted['clock_area_interval']))
    return dict(edges=edges,rows=out,input_sha256=ids+[hashlib.sha256(free_raw).hexdigest()],table_input_sha256=eh,
                area_budget_multiplier=str(AREA_MULTIPLIER),
                scope='Minimum observed discrete adjacent variation to fit the finite area budget on this carried tangent; no physical waveform, EOS or continuum estimate.')



def decide(raw):
    a=json.loads(raw)
    output=[]
    for v in a['rows']:
        H=np.array(v['normalized_reference_form'])
        R=np.array(v['normalized_interval_excess_forms'])
        z=v['exact_binary_widths']
        x=v['strict_free_reference_suppression']
        p=v['unrestricted_area_interval']
        result=solve(H,R,z,x,p[1])
        output.append(dict(**result,independent_reference_closure=v['independently_reclosed_reference_components'],
                           unrestricted_area_interval=p))
    return dict(**{k:v for k,v in a.items() if k!='rows'},rows=output,
                exact_normalized_matrix_input_sha256=hashlib.sha256(raw).hexdigest())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('root',type=Path)
    p.add_argument('--matrix-output',type=Path)
    a=p.parse_args()
    raw=(json.dumps(integrate(a.eos,a.root),indent=2,allow_nan=False)+'\n').encode()
    if a.matrix_output:
        with a.matrix_output.open('xb') as f:
            f.write(raw)
    print(json.dumps(decide(raw),indent=2,allow_nan=False))
