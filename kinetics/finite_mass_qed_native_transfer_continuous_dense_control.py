"""Independent exact-angle control on one published dense-order early panel."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_continuous_azimuth import three_continuous
from finite_mass_qed_native_transfer_three_azimuth_candidate_panel_compare import run as fixed_pair
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_timelike_pole_batched_absorption_reference import load

PANEL=3


def run(root,inputs):
    stock=inputs/'stock-mesh2-panels-000-003.jsonl'
    accepted=fixed_pair(root,stock,inputs,[2,3])
    if not all(r['passes_local_unchanged_tolerance'] for r in accepted['comparisons']):
        raise ArithmeticError('Both original local stock/candidate comparisons required')
    row=json.loads(stock.read_bytes().splitlines()[PANEL])
    f=inputs/f'candidate-2-{PANEL:03d}.json'
    candidate=json.loads(f.read_bytes())
    meta,ch,_=setup(root,2)
    d,t,_=load('fine')
    w,k,R,m=[meta[x] for x in ('omega','k','residue','mass')]
    a,b=row['limits']
    y,z=roots_legendre(6)
    q=(a+b)/2+(b-a)*y/2
    p=(b-a)*z/2
    occ=np.r_[0.,d['endpoint_scalar_occupations'],0.]
    idx=np.searchsorted(d['scalar_momentum_edges'],q)
    if min(idx)!=max(idx):
        raise ArithmeticError('Do not change the archived scalar hold')
    f0=occ[idx[0]]
    terms=[]
    for t,x in zip(q,p,strict=True):
        E=np.hypot(m,t)
        (A,B,D),S,L,h=angle(ch,k,w,R,E,'T',12,(12,6),t,allow_future_spacelike=True,
                             mirror_azimuth=True,transverse_vertex_kernel=three_continuous)
        c=x*t*t/E*np.array([(1+f0)*A,f0*B,A+f0*D])
        M=np.outer([1.,E,t*t/(E+m)],c)
        if (not np.isfinite(M).all() or np.min(M[:,:2])<0 or
            np.max(abs(M[:,0]-M[:,1]-M[:,2])/np.maximum(M[:,0],1e-65))>5e-13):
            raise ArithmeticError('Independent per-node ledger must be finite and affine')
        terms.append(dict(q=float(t),weight=float(x),coeff=M.tolist(),support=S.tolist(),panels=L))
    Z=np.sum([t['coeff'] for t in terms],axis=0)
    def compare(y):
        X=np.asarray(y['number_scalar_energy_and_centered_coefficients'])
        c=lambda U:(w-m)*U[0]-U[2]
        calc=lambda a,b:float(np.max(abs(a-b)/np.maximum(np.maximum(abs(a),abs(b)),1e-65)))
        return dict(number_scalar_centered=calc(X,Z),charged=calc(c(X),c(Z)))
    result=[compare(y) for y in (row,candidate)]
    if max(x for r in result for x in r.values())>3e-5:
        raise ArithmeticError('Whole early panel does not meet the original local drift gate')
    return dict(panel=PANEL,q=[a,b],outer_order=[6,12,12],comparison_order=['stock_N24','three_node_N34'],
                three_distinct_evaluator_differences=result,node_terms=terms,continuous_coefficients=Z.tolist(),
                stock_and_candidate_sha256=[sha256(p.read_bytes()).hexdigest() for p in (stock,f)],
                scope='Only original complete panel 3, not a prefix/full result or physical claim.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('inputs',type=Path)
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
