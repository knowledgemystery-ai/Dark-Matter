"""Exact 8-to-10 matched gross yields, cross the three fixed scalar donor histograms."""
import argparse
from hashlib import sha256
import json
from math import fsum
from pathlib import Path

import numpy as np

from early_pole_native_cold_bose_reweight import address,strip
from early_pole_native_cold_cross_factors import CellChart, DATE, SPECS, load, read
from early_pole_native_d8_8to10_joined_companion import older_rows
from early_pole_native_d8_8to10_weighted_run import context,finish,panel


def collapse(G,raw):
    y=[]
    for h in G:
        w=raw*np.c_[1+h,h]
        y.append([fsum(w[:,j]) for j in (0,1)])
    return y


def attribution(B,a,b):
    own=B[b,b]/B[a,a]
    hold=(np.log(B[b,a]/B[a,a])+np.log(B[b,b]/B[a,b]))/2
    don=(np.log(B[a,b]/B[a,a])+np.log(B[b,b]/B[b,a]))/2
    if np.max(abs(np.log(own)-hold-don))>8e-15:
        raise ArithmeticError('Symmetric log attribution on the exact same scope must close')
    return dict(native_weighted_ratio=own.tolist(),symmetric_scalar_donor_factor=np.exp(don).tolist(),
                symmetric_held_kernel_factor=np.exp(hold).tolist())


def run(root,scratch,accepted):
    a=accepted.read_bytes()
    core=json.loads(a)
    if json.loads(json.dumps(finish(root,scratch),allow_nan=False))!=core:
        raise ArithmeticError('Do not use any incomplete original D8 8–10 result')
    old_state=[]; occupants=[]; edge=None
    for k in (2,4,8):
        card,h=read(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        C=CellChart(load('fine')[0],SPECS['fine'],k,card['reference_x'])
        edges=C.ds.ed
        if edge is not None and not np.array_equal(edge,edges):
            raise ArithmeticError('Cannot cross different scalar-bin address spaces')
        edge=edges
        u=np.asarray(card['endpoint_occupation'][:C.ns])
        old_state.append(h); occupants.append(u)
    meshs=[]
    for m in (1,2):
        xx,_=older_rows(root,m)
        C,P=context(root,m)
        paths=(*xx,[dict(bounds=C[1][j:j+2],coeff=panel(root,m,scratch/f'mesh{m}',j,C,False)[0])
                         for j in P['exact_clipped_panel_ids']])
        V=[]; rawtot=[]
        for i,ks in enumerate(paths):
            I=address(edge,[p['bounds'] for p in ks])
            G=[u[I] for u in occupants]
            a=np.asarray([r['coeff'][0] for r in ks])
            raw=strip(a,G[i])[:,:2]
            t=collapse(G,raw)
            if max(abs(np.asarray(t[i])/[fsum(a[:,j]) for j in (0,1)]-1.))>6e-13:
                raise ArithmeticError('Exact original scalar weighted yields must reclose')
            V.append(t)
            rawtot.append([fsum(raw[:,j]) for j in (0,1)])
        B=np.asarray(V)
        W=np.asarray(rawtot)
        a1=attribution(B,0,1);a1['raw_kernel_ratio']=(W[1]/W[0]).tolist()
        a2=attribution(B,1,2);a2['raw_kernel_ratio']=(W[2]/W[1]).tolist()
        meshs.append(dict(mesh=m,raw=rawtot,all_crossed=B.tolist(),contrasts=[a1,a2]))
    for name in ('raw','all_crossed'):
        if np.max(abs(np.asarray(meshs[0][name])/np.asarray(meshs[1][name])-1))>6e-5:
            raise ArithmeticError('Original two-mesh comparison must resolve every crossed gross entry')
    return dict(aperture=core['q'],chart_levels=[2,4,8],columns=['forward','inverse'],
                same_bin_state_sha256=old_state,accepted_original_core_sha256=sha256(accepted.read_bytes()).hexdigest(),
                by_mesh=meshs,scope='Both complete matched same-state native apertures, exact finite scalar donor substitution only; not a physical causal attribution, unseen q gap, or continuum claim.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','scratch','accepted'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
