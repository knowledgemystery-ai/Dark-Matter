"""First complete-panel check of the distinct continuous azimuth branch."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_continuous_azimuth import three_continuous
from finite_mass_qed_native_transfer_quadratic_azimuth_bound import tightened
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_timelike_pole_batched_absorption_reference import load


def run(root,j):
    meta,ch,_=setup(root,j)
    stock=root/f'transfer-p{j}-az34-q4-2026-11-28.json'
    raw=stock.read_bytes()
    old=json.loads(raw)
    m,w,k,R=[meta[n] for n in ('mass','omega','k','residue')]
    if (old['panel']!=j or old['span']!=meta['limits'] or old['mass']!=m or
        old['omega']!=w or old['k']!=k or old['order']!=[4,8,8,34]):
        raise ArithmeticError('Expected completed original q4/8/8/34 panel')
    d,_,_=load('fine')
    lo,hi=meta['limits']
    x,v=roots_legendre(4)
    nodes=(lo+hi)/2+(hi-lo)*x/2
    weights=(hi-lo)*v/2
    ed=np.asarray(d['scalar_momentum_edges'])
    f=np.r_[0.,d['endpoint_scalar_occupations'],0.]
    ix=np.searchsorted(ed,nodes)
    if (min(ix)!=max(ix) or f[ix[0]]!=old['scalar_occupation'] or
        [s['q'] for s in old['node_terms']]!=nodes.tolist() or
        [s['q_weight'] for s in old['node_terms']]!=weights.tolist()):
        raise ArithmeticError('No changed radial, outer or scalar occupation allowed')
    B=np.zeros((3,3))
    node=[]
    for q,z,t in zip(nodes,weights,old['node_terms'],strict=True):
        E=np.hypot(m,q)
        (A,U,T),N,L,h=angle(ch,k,w,R,E,'T',8,(8,6),q,allow_future_spacelike=True,
                             mirror_azimuth=True,transverse_vertex_kernel=three_continuous)
        if N.tolist()!=t['support_counts'] or L!=t['angular_panels']:
            raise ArithmeticError('Original identical node supports must reclose')
        X=z*q*q/E*np.array([(1+f[ix[0]])*A,f[ix[0]]*U,A+f[ix[0]]*T])
        V=np.outer([1.,E,q*q/(E+m)],X)
        B+=V
        node.append(dict(q=float(q),weight=float(z),coefficients=V.tolist()))
    S=np.asarray(old['number_scalar_and_centered_coefficients'])
    c=lambda t:(w-m)*t[0]-t[2]
    dif=lambda x,y:float(np.max(abs(x-y)/np.maximum(np.maximum(abs(x),abs(y)),1e-65)))
    e,h=dif(S,B),dif(c(S),c(B))
    if max(e,h)>3e-5:
        raise ArithmeticError('The independently strengthened angular branch fails the original local scale')
    return dict(panel=j,q=meta['limits'],outer_orders=[4,8,8],continuous=True,archived_stock_azimuth=34,
                archived_stock_sha256=sha256(raw).hexdigest(),node_terms=node,coefficients=B.tolist(),
                maximum_moment_relative_difference=e,maximum_charged_relative_difference=h,
                analytical_positive_N34_only_bound=float(tightened(34)),
                scope='One complete original panel; changes only the azimuth evaluator, not a complete bridge comparison.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('j',type=int,choices=(2,227))
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
