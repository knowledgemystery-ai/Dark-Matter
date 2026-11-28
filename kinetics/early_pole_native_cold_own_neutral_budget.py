"""Compare number, total and centered energy at each held chart's own number root."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_exact_paired_bands import run as matched
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import EDGES,selected,totals


def analyze(A,mass):
    """Bands ordered by q; rows of each band are N, E and E−m."""
    A=np.asarray(A)
    if (A.shape!=(5,3,3) or np.any(A<=0.) or not np.isfinite(A).all()
            or np.max(abs((mass*A[:,0]+A[:,2])/A[:,1]-1.))>3e-13):
        raise ArithmeticError('Complete positive moments must satisfy energy centering')
    B,S=np.array([[fsum(A[:,i,j]) for i in range(3)] for j in (1,2)])
    roots=B/S
    n=roots[0]
    N=n*A[:,0,2]-A[:,0,1]
    X=n*A[:,2,2]-A[:,2,1]
    E=n*A[:,1,2]-A[:,1,1]
    net=fsum(X)
    if net>=0. or not roots[0]<roots[1]<roots[2]:
        raise ArithmeticError('Expected ordered number, energy and centered roots')
    if abs(fsum(N))>3e-15*B[0] or abs(fsum(E)-net)>2e-7*abs(net):
        raise ArithmeticError('Held number and rest-plus-centered identities must close')
    z=(roots[2]-n)*S[2]/S[1]
    if abs((roots[1]-n)-z)>3e-15*n:
        raise ArithmeticError('Full energy root must also close using stable centered identity')
    q=A[:,2,2]/A[:,0,2]
    w=A[:,2,1]/A[:,0,1]
    F=N*q
    G=A[:,0,1]*(q-w)
    U=N*(q+w)/2
    V=(n*A[:,0,2]+A[:,0,1])*(q-w)/2
    if np.max(abs(F+G-X))>6e-16*max(A[:,2,1]) or np.max(abs(U+V-X))>6e-16*max(A[:,2,1]):
        raise ArithmeticError('Both centered-rate decompositions must close band by band')
    if not (N[0]>0. and np.all(N[1:]<0.) and np.all(G<0.)):
        raise ArithmeticError('Distinct redistribution and within-band signs are unresolved')
    return dict(decomposition_absolute_error=float(max(np.max(abs(F+G-X)),np.max(abs(U+V-X)))),
                roots_number_total_centered=roots.tolist(),relative_number_to_total_shift=z/n,
                relative_number_to_centered_shift=(roots[2]-n)/n,
                by_band_number=N.tolist(),by_band_centered=X.tolist(),total_number_residual=fsum(N),
                centered_net=net,gross_inverse_centered_fraction=net/B[2],
                centered_loss_per_rebalanced_number=net/N[0],
                slope_reference_between_and_within=[F.tolist(),G.tolist()],
                symmetric_reference_between_and_within=[U.tolist(),V.tolist()],
                between_fraction_slope_symmetric=[fsum(F)/net,fsum(U)/net],
                measured_band_total_energy_closure_error=float(np.max(abs(E-(mass*N+X)))))


def from_ledger(path):
    L=read(path)
    Z=[]
    for a,b in zip(EDGES[:-1],EDGES[1:],strict=True):
        P=[x for x in L if a<=x['bounds'][0] and x['bounds'][1]<=b]
        if not P or P[0]['bounds'][0]!=a or P[-1]['bounds'][1]!=b:
            raise ArithmeticError('Only exact shared aperture edges allowed')
        Z.append(totals(np.array([x['coeff'] for x in P])))
    return analyze(Z,L[0]['scalar_mass'])


def run(root):
    p=root/f'early-pole-native-cold-exact-paired-bands-{DATE}.json'
    raw=p.read_bytes()
    if matched(root)!=json.loads(raw):
        raise ArithmeticError('Both source partitions must replay exactly')
    out=[]
    for m in (1,2):
        with TemporaryDirectory() as t:
            w=Path(t)
            L,O,Q,B,H,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',m)
            A,F=w/'2-low',w/'2-full'
            merge(O,L,Q,A)
            merge(A,B,H,F)
            selected(root,m,w,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
            out.append([from_ledger(F),from_ledger(w/f'full-{m}.jsonl')])
    z=np.array([[v['centered_net'] for v in r] for r in out])
    if np.max(abs(z[0]/z[1]-1.))>1e-8:
        raise ArithmeticError('Centered number-neutral result must reproduce on both meshes')
    return dict(band_edges=list(EDGES),levels=[2,4],by_mesh=out,source_receipt_sha256=hashlib.sha256(raw).hexdigest(),
                scope='Each held chart at its own full-band number root. Kinetic centered versus full scalar energy are distinct; no physical history, photon occupation, or D8 inference.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
