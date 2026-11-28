"""Test scalar-q order on one native pre-crossing transfer panel with fixed azimuth budget."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_azimuth_bound import envelope
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_timelike_pole_batched_absorption_reference import load

PANEL=2
AZIMUTH=34


def run(root,order):
    info,ch,_=setup(root,PANEL)
    lo,hi=info['limits']
    k,w,m,R=[info[x] for x in ('k','omega','mass','residue')]
    if lo<=0 or np.hypot(m,hi)>=w or envelope(AZIMUTH)>=6e-6:
        raise ArithmeticError('Fixed pre-crossing panel and azimuth-only bound are required')
    d,_,_=load('fine')
    ed=np.asarray(d['scalar_momentum_edges'])
    occ=np.r_[0.,d['endpoint_scalar_occupations'],0.]
    x,a=roots_legendre(order)
    qs=(lo+hi)/2+(hi-lo)*x/2
    ws=(hi-lo)*a/2
    ix=np.searchsorted(ed,qs)
    if min(ix)!=max(ix):
        raise ArithmeticError('This exact q panel crosses an occupation edge')
    f=occ[ix[0]]
    terms=[]
    for q,z in zip(qs,ws,strict=True):
        E=np.hypot(q,m)
        v,N,L,err=angle(ch,k,w,R,E,'T',8,(8,AZIMUTH),q,allow_future_spacelike=True,mirror_azimuth=True)
        F,B,D=v
        gross=z*q*q/E*np.array([(1+f)*F,f*B,F+f*D])
        M=np.outer([1,E,q*q/(E+m)],gross)
        if (not np.isfinite(M).all() or min(M[:,:2].ravel())<=0 or
                np.max(abs(M[:,0]-M[:,1]-M[:,2])/M[:,0])>5e-13):
            raise ArithmeticError('One weighted q node did not close')
        terms.append(dict(q=float(q),q_weight=float(z),q_node_coefficients=M.tolist(),
                          angular_panels=int(L),angular_knot_defect=err,support_counts=N.tolist(),
                          scalar_shell=int(ix[0])))
    A=np.array([r['q_node_coefficients'] for r in terms]).sum(axis=0)
    if np.max(abs((m*A[0]+A[2])/A[1]-1.))>5e-13:
        raise ArithmeticError('The total plus centered moments did not reclose')
    return dict(panel=PANEL,span=info['limits'],omega=w,k=k,mass=m,
                order=[order,8,8,AZIMUTH],scalar_occupation=f,node_terms=terms,
                previous_rejected_archives_sha256=info['archive_sha256'],
                source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                number_scalar_and_centered_coefficients=A.tolist(),
                charged_energy_coefficients=((w-m)*A[0]-A[2]).tolist(),
                scope='One pre-crossing native panel, stock frozen state; not a rate for the whole bridge.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('q_order',type=int,choices=(4,6))
    a=p.parse_args()
    print(json.dumps(run(a.root,a.q_order),indent=2,allow_nan=False))
