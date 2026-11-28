"""Optional three-heavy-node azimuth evaluator for one isolated held canary."""
import argparse
import json
from math import sqrt
from pathlib import Path
from time import perf_counter

import numpy as np

from finite_mass_qed_native_transfer_axis_probe import setup
from finite_mass_qed_native_transfer_azimuth_bound import RBAR
from finite_mass_qed_native_transfer_quadratic_azimuth_bound import tightened
from finite_mass_qed_timelike_pole_angular_reference import angle
from finite_mass_qed_transverse_factorized_spinor_reference import denominator
from finite_mass_qed_transverse_real_pauli_reference import transverse_real_pauli

N=34
TARGETS=(2,227)


def three_node(P,B,K,M,m):
    if P.shape!=B.shape or P.shape[-2:]!=(3,4):
        raise ArithmeticError('Require three reflected azimuth nodes and on-shell four-vectors')
    w,k=K[0],K[3]
    mu2=(w-k)*(w+k)
    if not (mu2>0 and sqrt(mu2)<2*m):
        raise ArithmeticError('Frozen forward nonsingular transverse pole required')
    c=sqrt(3.)/2.
    pol=np.cos((np.arange(N//2)+.5)*(2*np.pi/N))
    L=mu2+2*denominator(P,M,w,k)
    R=mu2-2*denominator(B,m,w,k)
    if np.any(L<=0.) or np.any(R>=0.):
        raise ArithmeticError('Unexpected denominator orientation')
    def interp(D):
        zero=D[:,1]
        slope=(D[:,0]-D[:,2])/(2*c)
        if np.max(abs((D[:,0]+D[:,2])/(2*zero)-1.))>3e-13:
            raise ArithmeticError('Azimuth propagator did not reproduce its linear harmonic')
        v=slope/zero
        if np.any(abs(v)>float(RBAR)+1e-13):
            raise ArithmeticError('Propagator outside the native analytical bound')
        return v, D/zero[:,None]
    r,l=interp(L)
    s,g=interp(R)
    Y=transverse_real_pauli(P,B,K,M,m)*(l*g)**2
    a=Y[:,1]
    b=(Y[:,0]-Y[:,2])/(2*c)
    d=((Y[:,0]+Y[:,2])/2.-a)/(c*c)
    numerator=a[:,None]+b[:,None]*pol+d[:,None]*pol**2
    denom=((1+r[:,None]*pol)*(1+s[:,None]*pol))**2
    raw=numerator/denom
    scale=np.maximum(np.max(abs(raw),axis=1),1e-65)
    if np.any(np.min(raw,axis=1)<-2e-12*scale) or not np.isfinite(raw).all():
        raise ArithmeticError('Three-node method violated nonnegative spin sum')
    mean=np.maximum(raw,0.).mean(axis=1)
    return np.repeat(mean[:,None],3,axis=1)


def run(root,j):
    if tightened(N)>=1e-7:
        raise ArithmeticError('Analytical azimuth comparator bound required')
    meta,ch,E=setup(root,j)
    def one(n,kernel):
        t=perf_counter()
        x=angle(ch,meta['k'],meta['omega'],meta['residue'],E,'T',8,(8,n),meta['q'],
                allow_future_spacelike=True,mirror_azimuth=True,transverse_vertex_kernel=kernel)
        return x,perf_counter()-t
    a,u=one(N,None)
    b,v=one(6,three_node)
    delta=float(np.max(abs(a[0]-b[0]))/max(a[0][:2]))
    inverse=float(abs(a[0][1]/b[0][1]-1.))
    if max(delta,inverse)>3e-10 or not np.array_equal(a[1],b[1]) or a[2:]!=b[2:]:
        raise ArithmeticError(('Reflected stock and three-node angular outputs differ',delta,inverse))
    return dict(panel=j,q=meta['q'],ambient=[8,8],full_stock_azimuth=N,full_heavy_equivalent=6,
                three_node_output_stencil=N,stock=a[0].tolist(),candidate=b[0].tolist(),
                normalized_max_defect=delta,inverse_relative_defect=inverse,support=a[1].tolist(),
                angular_subpanels=a[2],native_archives_sha256=meta['archive_sha256'],
                scope='Fixed-q pointwise numerical equivalence only. No integrated rate or guaranteed wall-time.',
                local_wall_seconds_once=[u,v])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('panel',type=int,choices=TARGETS)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.panel),indent=2,allow_nan=False))
