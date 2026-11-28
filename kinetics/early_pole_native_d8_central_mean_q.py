"""Bound normalized central first q across both admitted D2/D4/D8 quadratures."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import CellChart,SPECS,load,read as read_card
from early_pole_native_cold_mean_from_centered_energy import conditional_q
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import selected
from early_pole_native_d8_central_exact_chart_comparison import run as admitted
from early_pole_native_d8_central_direct_q import TARGET,BOUNDS,TOL,basis
from early_pole_native_d8_central_weight_cross import Q

LEVELS=(2,4,8)


def hull(xs):
    a=np.asarray(xs)
    return np.stack([a[...,0].min(axis=0),a[...,1].max(axis=0)],axis=-1)


def linear(intervals, weights):
    z=np.asarray(intervals)
    w=np.asarray(weights)
    if z.shape!=(len(w),2) or np.any(z[:,0]>z[:,1]):
        raise ArithmeticError('Expected a support interval for each weight')
    return [fsum(w*np.where(w>=0,z[:,0],z[:,1])),
            fsum(w*np.where(w>=0,z[:,1],z[:,0]))]


def exact_rows(root, raw, mesh):
    with TemporaryDirectory() as d:
        x=Path(d)
        l,o,p,v,h,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',mesh)
        z,f=x/'low.jsonl',x/'full-d2.jsonl'
        merge(o,l,p,z); merge(z,v,h,f)
        selected(root,mesh,x,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
        return [[r for r in read(j) if Q[0]<=r['bounds'][0]<r['bounds'][1]<=Q[1]]
                for j in (f,x/f'full-{mesh}.jsonl',raw)]


def support(rows, count):
    q=np.asarray([r['bounds'] for r in rows])
    if (q.shape!=(count,2) or q[0,0]!=Q[0] or q[-1,1]!=Q[1]
            or np.any(q[:,0]>=q[:,1]) or not np.array_equal(q[1:,0],q[:-1,1])):
        raise ArithmeticError('Complete exact central aperture only')
    return q


def data(root, raw, mesh, direct):
    out=[]
    for k,rows,ct in zip(LEVELS,exact_rows(root,raw,mesh),(10,15,34),strict=True):
        q=support(rows,ct)
        V=np.asarray([r['coeff'] for r in rows])
        mass=rows[0]['scalar_mass']
        if (min(V.ravel())<=0 or np.any(~np.isfinite(V)) or
            np.max(abs((mass*V[:,0,:]+V[:,2,:])/V[:,1,:]-1.))>4e-13):
            raise ArithmeticError('Original positive ledgers must close independently')
        card,_=read_card(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        s=CellChart(load('fine')[0],SPECS['fine'],k,card['reference_x'])
        bins=address(s.ds.ed,q)
        f=np.asarray(card['endpoint_occupation'])[bins]
        if min(f)<=0:
            raise ArithmeticError('Removing inverse scalar factor requires positive occupation')
        if len(set(bins))!=3:
            raise ArithmeticError('Need exactly three held scalar bins')
        summary=[]
        for weighted in (True,False):
            cols=[]
            for c in (0,1):
                G=V[:,0,c]
                H=V[:,2,c]
                B=conditional_q(q,G,H,mass)
                a=G if weighted else G/((1+f) if c==0 else f)
                P=a/fsum(a)
                j=next((j for j,r in enumerate(rows) if r['panel']==TARGET),None) if k==2 else None
                local_width=local_mass=rest=None
                if j is not None:
                    if rows[j]['bounds']!=BOUNDS:
                        raise ArithmeticError('Selected q support changed')
                    orig=np.diff(B)[:,0]
                    local_mass=float(P[j])
                    local_width=P[j]*orig[j]/fsum(P*orig)
                    rest=linear(np.delete(B,j,axis=0),np.delete(P,j))
                    if direct is not None:
                        value=direct['local_mean_q'][c]
                        if not B[j,0]<=value<=B[j,1]:
                            raise ArithmeticError('Direct q is outside the original panel bounds')
                        B[j]=np.clip([value*(1-3e-13),value*(1+3e-13)],*B[j])
                unique=np.unique(bins)
                counts=np.asarray([fsum(P[bins==i]) for i in unique])
                shapes=[linear(B[bins==i],P[bins==i]/x) for i,x in zip(unique,counts,strict=True)]
                cols.append(dict(mean=linear(B,P),weights=counts.tolist(),cell_means=shapes,cell_ids=unique.tolist(),
                                 target_width_share=local_width,target_gross_share=local_mass,
                                 target_other_panels=rest))
            summary.append(cols)
        out.append(summary)
    return out


def compare(levels):
    results=[]
    for w in (0,1):
        processes=[]
        for c in (0,1):
            a,b,d=[x[w][c] for x in levels]
            bounds=[x['mean'] for x in (a,b,d)]
            first=linear(bounds[:2],[-1,1])
            second=linear(bounds[1:],[-1,1])
            spacing=linear(bounds,[-1,2,-1])
            p,r=np.asarray(b['weights']),np.asarray(d['weights'])
            if p.shape!=r.shape or len(p)!=3 or not a['cell_ids']==b['cell_ids']==d['cell_ids']:
                raise ArithmeticError('Same three exact scalar cells required')
            B,C=np.asarray(b['cell_means']),np.asarray(d['cell_means'])
            between=linear((B+C)/2,r-p)
            within=linear(C-B[:,::-1],(r+p)/2)
            if (between[0]+within[0]>second[1] or between[1]+within[1]<second[0]):
                raise ArithmeticError('Between/within-cell decomposition must include the shift')
            processes.append(dict(mean_q_D2_D4_D8=bounds,D4_minus_D2=first,D8_minus_D4=second,
                      first_minus_second_increment=spacing,second_smaller_sign=int(spacing[0]>0)-int(spacing[1]<0),
                      target_gross_share=a['target_gross_share'],target_bound_width_share=a['target_width_share'],
                      sufficient_local_mean_for_smaller_second=(2*bounds[1][0]-bounds[2][1]-a['target_other_panels'][1])/a['target_gross_share'],
                      D4_to_D8_between_bins=between,D4_to_D8_within_bins=within,
                      gross_bin_shares_D2_D4_D8=[x['weights'] for x in (a,b,d)]))
        results.append(processes)
    return results


def audited_direct(root, paths):
    if not paths:
        return [None,None]
    if len(paths)!=2:
        raise ArithmeticError('Two ordered direct-q panel receipts required')
    out=[]
    M=[]
    for i,f in enumerate(paths,1):
        v=json.loads(f.read_bytes())
        old,digest,c,_,_=basis(root,i)
        x=np.asarray(v['number_total_centered_and_q'])
        if (v['mesh']!=old['mesh'] or v['panel']!=TARGET or v['bounds']!=BOUNDS or
            v['state_sha256']!=c['card_hash'] or v['combined_partition_sha256']!=digest or
            x.shape!=(4,3) or min(x.ravel())<=0 or not np.isfinite(x).all() or
            np.max(abs(x[:3]/old['coeff']-1.))>TOL or
            list(x[3,:2]/x[0,:2])!=v['local_mean_q']):
            raise ArithmeticError('Direct q did not reproduce the exact native panel')
        M.append(x);out.append(v)
    if np.max(abs(M[0]/M[1]-1.))>TOL:
        raise ArithmeticError('Direct q panel remains underresolved')
    return out


def run(root, files):
    orig=root/f'early-pole-native-d8-central-exact-chart-comparison-{DATE}.json'
    raw=[root/f'fine-d8-central-cold-stock-mesh{m}-{DATE}.jsonl.gz' for m in (1,2)]
    if json.loads(json.dumps(admitted(root,raw),allow_nan=False))!=json.loads(orig.read_bytes()):
        raise ArithmeticError('Need original complete exact stock central gate')
    direct=audited_direct(root,files)
    a=[compare(data(root,p,m,r)) for m,(p,r) in enumerate(zip(raw,direct,strict=True),1)]
    keys=('mean_q_D2_D4_D8','D4_minus_D2','D8_minus_D4','first_minus_second_increment',
          'D4_to_D8_between_bins','D4_to_D8_within_bins')
    pairs=[[{k:hull([z[w][c][k] for z in a]).tolist() for k in keys} for c in (0,1)] for w in (0,1)]
    for cols in pairs:
        for c in cols:
            if min(c['D4_minus_D2'][0],c['D8_minus_D4'][0])<=0:
                raise ArithmeticError('Both observed refinements must resolve upward shifts')
            l,h=c['first_minus_second_increment']
            c['second_smaller_sign']=int(l>0)-int(h<0)
    digest=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
    return dict(q=Q,level_order=LEVELS,measure_order=['native_weighted','raw_scalar_factors_removed'],
                gross_column_order=['forward','inverse'],target_panel=TARGET,target_bounds=BOUNDS,
                exact_comparison_sha256=digest(orig),direct_q_receipt_sha256=[digest(f) for f in files],
                both_mesh_hull=pairs,by_mesh=a,
                scope='Fixed held central gross means, not rates or physical spectra. Observed paired quadratures and exact within-panel moment bounds, not a continuum error estimate.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('receipts',type=Path,nargs='*')
    a=p.parse_args()
    print(json.dumps(run(a.root,a.receipts),indent=2,allow_nan=False))
