"""Check full planned third scalar-node geometry without evaluating a spin sum."""
import argparse
from math import hypot
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_scalar_bridge_receipt import read
from finite_mass_qed_native_third_candidate_admission import ARCHIVE,source
from finite_mass_qed_native_third_candidate_shard import sign_and_transfer
from finite_mass_qed_timelike_pole_batched_absorption_reference import load


def run(root):
    q=source(root)
    x=read(root/ARCHIVE)
    d,_,_=load('third')
    w,m=q['omega'],q['scalar_mass']
    edges=np.asarray(d['scalar_momentum_edges'])
    n=[]
    for order in (4,6):
        a=roots_legendre(order)[0]
        Z=[[],[]]
        for i,r in enumerate(x):
            lo,hi=r['limits']
            p=(lo+hi)/2+(hi-lo)*a/2
            if not np.all((p>lo)&(p<hi)) or len(set(np.searchsorted(edges,p)))!=1:
                raise ArithmeticError('Stock scalar support cells do not resolve the allocated nodes')
            for j,v in enumerate(p):
                s,T=sign_and_transfer(v,m,w)
                if s!=(-1 if i<223 else 1) or np.sign(hypot(m,v)-w)!=s:
                    raise ArithmeticError('Proposed quadrature node crossed the original stock sign cut')
                ratio=abs((hypot(m,v)-w)/T-1.)
                Z[int(s>0)].append((abs(T),i,j,float(v),ratio))
        n.append(dict(q_order=order,counts=[len(A) for A in Z],
                      nearest_to_crossing_before_after=[
                          dict(absolute_distance=z[0],panel=z[1],node=z[2],q=z[3]) for z in map(min,Z)],
                      max_naive_relative_subtraction_difference_before_after=[max(q[-1] for q in s) for s in Z]))
    return dict(grid='third',scope=[.0015,.004],checked_outer_scalar_rules=n,
                archived_336_scalar_panel_sha256=q['archive'],
                status='Geometry-only; no spin sum, integrated rate, approved third candidate or physical result.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
