"""Install the frozen future D8 upper start on the existing D2/D4 charts."""
import argparse
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_endpoint_continuum_cold_band_receipt import read,reduce
from early_pole_endpoint_fine_d4_cold_continuum_ladder import DATE,unpacked_hash
from early_pole_native_cold_bose_reweight import address,strip
from early_pole_native_cold_cross_factors import CellChart,load,SPECS,read as state_read
from early_pole_native_cold_lowest_exact_aperture import positive_affine
from early_pole_native_d8_upper_edge_coarse_check import PLAN_HASH
from early_pole_native_d4_exact_partition import totals
from early_pole_native_d8_planned_upper_real import digest

Q=[1.0689130895889085e-5,1.5e-5]
SPLIT={2:(33,[1.0393476006460995e-5,Q[0],1.0719657480566917e-5]),
       4:(77,[1.0657759043444783e-5,Q[0],1.0697249033598877e-5])}
TOL=6e-5


def plan(root):
    a=(root/f'early-pole-native-d8-raw-band-plan-{DATE}.json').read_bytes()
    P=json.loads(a)
    if digest(a)!=PLAN_HASH or P['planned']['span']!=Q:
        raise ArithmeticError('Exact preregistered upper aperture required')
    return P


def prep(root,w,k,m,compute=False):
    plan(root)
    z=json.loads((root/f'early-pole-fine-d4-cold-continuum-ladder-{DATE}.json').read_bytes())
    ix={2:1,4:2}[k]
    p=root/f'fine-d{k}-endpoint-continuum-cold-{m}.jsonl.gz'
    s,h=state_read(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
    if h!=z['cards'][ix]['state_sha256_uncompressed'] or unpacked_hash(p)!=z['raw_uncompressed_sha256'][ix][m-1]:
        raise ArithmeticError('Original admitted D2/D4 ledgers and states required')
    _,b,meta=reduce(p)
    c=stock(s,m,None,topology_only=True)
    if c['edges']!=[b[0][0],*[v for _,v in b]] or any(c[j]!=v for j,v in meta.items()):
        raise ArithmeticError('Stock original support must replay')
    j,split=SPLIT[k]
    f=w/f'upper-match-d{k}-mesh{m}.jsonl'
    M=stock(s,m,f,topology_only=True,splits=[split],patch_only=True)
    if M['recalculated_panel_indices']!=[j,j+1] or M['edges'][j:j+3]!=split:
        raise ArithmeticError('Only the exact upper cut children are admissible')
    if compute:
        stock(s,m,f,splits=[split],patch_only=True)
    return s,p,f,M


def convert(s,k,rows):
    d=CellChart(load('fine')[0],SPECS['fine'],k,s['reference_x'])
    w=np.asarray(s['endpoint_occupation'][:d.ns])[address(d.ds.ed,[r['bounds'] for r in rows])]
    a=np.array([r['coeff'] for r in rows])
    T=np.stack([strip(a[:,i],w) for i in range(3)],axis=1)
    for z in T: positive_affine(z,rows[0]['scalar_mass'])
    return a,T


def finish(root,w):
    P=plan(root)
    figures=[]
    all_=[]
    for k in (2,4):
        Z=[]; V=[]
        with TemporaryDirectory() as d:
            for m in (1,2):
                s,p,f,M=prep(root,w,k,m)
                r=read(f)
                j,_=SPLIT[k]
                if [x['panel'] for x in r]!=[j,j+1]:
                    raise ArithmeticError('Both exact upper-reference children required')
                child=np.asarray([x['coeff'] for x in r])
                for a in child: positive_affine(a,M['scalar_mass'])
                err=float(np.max(abs(child.sum(axis=0)/np.asarray(read(p)[j]['coeff'])-1.)))
                if err>TOL:
                    raise ArithmeticError('Every parent component must close')
                out=Path(d)/f'merged-{m}.jsonl'
                merge(p,f,M,out)
                rows=read(out)
                bands=[x for x in rows if Q[0]<=x['bounds'][0]<x['bounds'][1]<=Q[1]]
                if (bands[0]['bounds'][0],bands[-1]['bounds'][1])!=tuple(Q):
                    raise ArithmeticError('Exact common upper domain required')
                A,B=convert(s,k,bands)
                A0,B0=convert(s,k,rows)
                land=totals(B0)
                fraction=(totals(B)[0,:2]/land[0,:2]).tolist()
                old=dict((tuple(t),v) for t,v in zip(P['coverage_labels'],P['planned']['coverage'],strict=True))
                for label,x in zip(('forward','inverse'),fraction,strict=True):
                    l,h=old[k,m,label]
                    if not l-3e-13<=x<=h+3e-13:
                        raise ArithmeticError('Exact comparison must agree with old positive support-only coverage')
                Z.append(dict(mesh=M['mesh'],panels=len(bands),parent_componentwise_reclosure=err,patch_sha256=unpacked_hash(f),
                              raw_coverage_fraction_on_this_chart=fraction,
                              weighted_moments=totals(A).tolist(),raw_moments=totals(B).tolist()))
                V.append([A,B])
        pair=float(np.max(abs(np.asarray(V[0])/np.asarray(V[1])-1.)))
        if pair>TOL:
            raise ArithmeticError('Exact upper comparison requires paired component resolution')
        figures.append(dict(level=k,by_mesh=Z,maximum_paired_component_difference=pair))
        all_.append(Z)
    contrasts={}
    for f in ('raw_moments','weighted_moments'):
        a,b=[np.asarray([v[f] for v in z]) for z in all_]
        contrasts[f]=[np.min(b,axis=0)/np.max(a,axis=0),np.max(b,axis=0)/np.min(a,axis=0)]
    return dict(q=Q,charts=figures,D4_over_D2_moment_low_high={k:np.asarray(v).tolist() for k,v in contrasts.items()},
                exact_plan_sha256=PLAN_HASH,
                scope='Exact upper-reference aperture on held D2/D4 only, stock two-mesh comparison. No result, total, or raw coverage on D8, no spatial convergence or physical occupation.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('scratch',type=Path)
    p.add_argument('mode',choices=('plan','d2m1','d2m2','d4m1','d4m2','finish'))
    a=p.parse_args(); a.scratch.mkdir(parents=True,exist_ok=True)
    if a.mode=='finish':
        print(json.dumps(finish(a.root,a.scratch),indent=2,allow_nan=False))
    else:
        pairs=((2,1),(2,2),(4,1),(4,2)) if a.mode=='plan' else ((int(a.mode[1]),int(a.mode[3])),)
        for k,m in pairs:
            v=prep(a.root,a.scratch,k,m,a.mode!='plan')[-1]
            print(json.dumps(dict(level=k,mesh=v['mesh'],children=v['recalculated_panel_indices'])),flush=True)
