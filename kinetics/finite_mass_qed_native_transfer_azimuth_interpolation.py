"""Pointwise canary for denominator-cleared transverse azimuth interpolation."""
import argparse
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.chebyshev import chebval

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_azimuth_geometry import fixed_energy,run as geometry
from finite_mass_qed_timelike_pole_batched_absorption_reference import reduce_vertex,norm_spinors


def event(root,panel,c,e):
    meta,(P,F),es=setup(root,panel)
    M,m=P.m,F.m
    q,k,w=(meta[j] for j in ('q','k','omega'))
    T=np.array([es-w,q*np.sqrt((1-c)*(1+c)),0.,q*c-k])
    t=T[0]; v=np.linalg.norm(T[1:])
    s=(t-v)*(t+v)
    if s>=0:
        raise ArithmeticError('Only real supported spacelike events are tested')
    A=M*M+s-m*m
    L,R,B,z,p=[x.item() for x in fixed_energy(M,m,w,k,t,v,T[1:],A,np.array([e]))]
    U=T[1:]/v
    X=np.array([U[2],0.,-U[0]])
    Y=np.array([0.,1.,0.])
    K=np.array([w,0.,0.,k])
    pole=np.eye(4)[1:3]

    def weights(f):
        x=np.cos(f)
        return ((1+B/L*x)*(1-B/R*x))**2

    def precise(f):
        mom=z*U+p*(np.cos(f)[:,None]*X+np.sin(f)[:,None]*Y)
        pv=np.column_stack([np.full(len(f),e,dtype=f.dtype),mom])
        bv=pv-T.astype(f.dtype)
        return sum(norm_spinors(pv,bv,M,m,reduce_vertex(pv,bv,K.astype(f.dtype),M,m,u)) for u in pole)

    def trial(dtype):
        def grid(n):
            pi=np.arccos(dtype(-1))
            return (np.arange(n//2,dtype=dtype)+dtype(.5))*(2*pi/n)

        phi=grid(18)
        h=precise(phi)*weights(phi)
        v=np.cos(np.arange(9,dtype=dtype)[:,None]*phi)
        coeff=(v@h)/len(phi)
        coeff[1:]*=2
        qref=grid(96)
        actual=precise(qref)
        scale=max(actual)
        if not scale>0 or not np.all(np.isfinite(coeff)):
            raise ArithmeticError('Pointwise canary must have finite positive spin sum')
        approx=chebval(np.cos(qref),coeff)/weights(qref)
        diff=float(np.max(abs(approx-actual))/scale)
        rates=[float(precise(grid(n)).mean()) for n in (12,18,24,96)]
        cheap=[float(np.mean(chebval(np.cos(grid(n)),coeff)/weights(grid(n)))) for n in (12,18,24,96)]
        drift=float(max(abs(np.asarray(cheap)/rates-1.)))
        return dict(raw_full_spin_12_18_24_96=rates, reconstructed_spin_12_18_24_96=cheap,
                    heldout_max_point_defect=diff, max_average_defect=drift,
                    passes_3e_minus_12=bool(max(diff,drift)<=3e-12),
                    denominator_cleared_coefficients=[float(x) for x in coeff])

    plain=trial(np.float64)
    wide=trial(np.longdouble)
    if not wide['passes_3e_minus_12']:
        raise ArithmeticError(('Extended interpolation not admitted',panel,c,e,wide['heldout_max_point_defect']))
    return dict(panel=panel,cosine=c,parent_energy=e,double=plain,extended=wide,
                scope='One geometric archive event only; no summation over charged energies, q, or reconstructed populations.')


def run(root):
    out=[]
    for i in (2,227):
        a=geometry(root,i)
        rows=[a[j] for j in ('first_propagator','second_propagator')]
        indices=sorted({(x['cosine_at_worst_grid_node'],x['parent_energy_at_worst_grid_node']) for x in rows})
        out.extend(event(root,i,c,e) for c,e in indices)
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.root),indent=2,allow_nan=False))
