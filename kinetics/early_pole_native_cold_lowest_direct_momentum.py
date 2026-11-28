"""Replay the dominant low-band D2 child and retain its direct first q moment."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import roots_legendre

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import CellChart,K,SPECS,angle,load,native
from early_pole_native_cold_lowest_exact_aperture import DATE,Q,contract,finish as lowest
from early_pole_native_cold_mean_from_centered_energy import conditional_q

TARGET=7
TOL=6e-5


def replay_child(root,m):
    p=root/f'cold-lowest-exact-aperture-patches-{DATE}'
    path,_,card,top,_=contract(root,p,2,m)
    wants=read(path)
    if [r['panel'] for r in wants]!=[TARGET,TARGET+1] or wants[0]['bounds'][1]!=Q[1]:
        raise ArithmeticError('Expected exactly the original pair of low-cut children')
    old=wants[0]
    c=native(root,2)
    mass,w,R=[c[s] for s in ('scalar_mass','omega','residue')]
    if (mass,w,R)!=(top['scalar_mass'],top['omega'],top['residue']):
        raise ArithmeticError('Held stock quadrature pole must reproduce exactly')
    d=CellChart(load('fine')[0],SPECS['fine'],2,card['reference_x'])
    f=card['endpoint_occupation'][int(address(d.ds.ed,[old['bounds']])[0])]
    a,b=old['bounds']
    x,v=roots_legendre(top['mesh'][0])
    n,outer,inner,az=top['mesh']
    mat=np.zeros((4,3))
    for q,z in zip((a+b)/2+(b-a)*x/2,(b-a)*v/2,strict=True):
        E=np.hypot(q,mass)
        F,B,S=angle(c['charges'],K,w,R,E,'T',outer,(inner,az),q,occupation_callbacks=c['callbacks'])[0]
        mat+=z*q*q/E*np.outer([1.,E,q*q/(E+mass),q],[(1.+f)*F,f*B,F+f*S])
    A=np.asarray(old['coeff'])
    err=float(np.max(abs(mat[:3]/A-1.)))
    if err>TOL or min(mat.ravel())<=0.:
        raise ArithmeticError('Direct q replay must recover all nine independently admitted terms')
    frac=mat[3]/mat[0]
    if not np.all((a<frac)&(frac<b)):
        raise ArithmeticError('Direct conditional q outside exact panel support')
    return dict(mesh=top['mesh'],panel=TARGET,bounds=old['bounds'],state_sha256=c['card_hash'],
                patch_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),number_total_centered_and_q=mat.tolist(),
                maximum_replayed_component_difference=err)


def refine(root,files):
    if len(files)!=2:
        raise ArithmeticError("Exact replay receipts from both ordered meshes required")
    p=root/f'cold-lowest-exact-aperture-patches-{DATE}'
    J=root/f'early-pole-native-cold-lowest-exact-aperture-{DATE}.json'
    z=json.loads(J.read_bytes())
    if lowest(root,p)!=z:
        raise ArithmeticError('Prior exact low split must replay')
    cards=[json.loads(f.read_bytes()) for f in files]
    out=[]
    across=[]
    for m,x in enumerate(cards,1):
        pair=[]
        for k in (2,4):
            f,o,_,t,_=contract(root,p,k,m)
            with TemporaryDirectory() as d:
                u=Path(d)/'joined.jsonl';merge(o,f,t,u)
                rows=[r for r in read(u) if r['bounds'][1]<=Q[1]]
            A=np.array([r['coeff'] for r in rows])
            q=np.array([r['bounds'] for r in rows])
            local=[]
            for col in (0,1):
                B=conditional_q(q,A[:,0,col],A[:,2,col],t['scalar_mass'])
                W=A[:,0,col]/fsum(A[:,0,col])
                C=B.copy()
                if k==2:
                    a=np.asarray(x['number_total_centered_and_q'])
                    if (x['mesh']!=t['mesh'] or x['panel']!=TARGET or x['bounds']!=q[TARGET].tolist()
                        or x['state_sha256']!=z0(root,k) or x['patch_sha256']!=hashlib.sha256(f.read_bytes()).hexdigest()
                        or np.max(abs(a[:3]/A[TARGET]-1.))>TOL):
                        raise ArithmeticError('Direct q replay and accepted reference need identical provenance')
                    v=a[3,col]/a[0,col]
                    if not B[TARGET,0]<=v<=B[TARGET,1]:
                        raise ArithmeticError('Replayed mean must satisfy the original support and moment bracket')
                    C[TARGET]=[v-1e-12*v,v+1e-12*v]
                local.append(dict(prior=[fsum(W*v) for v in B.T],refined=[fsum(W*v) for v in C.T],
                    old_total_interval_width=fsum(W*np.diff(B).ravel()),
                    chosen_panel_width_share=(W[TARGET]*(B[TARGET,1]-B[TARGET,0])/fsum(W*np.diff(B).ravel())) if k==2 else None))
            pair.append(local)
        comparisons=[]
        for col in (0,1):
            a,b=[v[col]['refined'] for v in pair]
            comparisons.append([b[0]-a[1],b[1]-a[0]])
        across.append(np.asarray(x['number_total_centered_and_q']))
        out.append(dict(D2_then_D4=pair,D4_minus_D2_forward_then_inverse=comparisons))
    err=float(np.max(abs(across[0]/across[1]-1.)))
    if err>TOL:
        raise ArithmeticError('Direct q replay underresolved across the two observed meshes')
    diff=np.array([x['D4_minus_D2_forward_then_inverse'] for x in out])
    final=np.c_[diff[:,:,0].min(axis=0),diff[:,:,1].max(axis=0)]
    return dict(q=Q,by_mesh=out,D4_minus_D2_forward_then_inverse=final.tolist(),
                max_relative_replay_spread=err,
                scope='Exact node q moment only for the largest-width D2 child; all other means stay bounded by their archived moments. Two held quadratures, not a continuum error or physical spectrum.')


def z0(root,k):
    import gzip
    p=root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz'
    return hashlib.sha256(gzip.decompress(p.read_bytes())).hexdigest()


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('mode',choices=('mesh1','mesh2','refine'))
    p.add_argument('files',type=Path,nargs='*')
    a=p.parse_args()
    z=refine(a.root,a.files) if a.mode=='refine' else replay_child(a.root,int(a.mode[-1]))
    print(json.dumps(z,indent=2,allow_nan=False))
