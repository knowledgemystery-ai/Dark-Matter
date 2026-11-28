"""Weighted and raw conditional mean q in the accepted middle aperture."""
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
from early_pole_native_cold_cross_factors import CellChart,DATE,SPECS,load,read as read_card
from early_pole_native_cold_mean_from_centered_energy import conditional_q
from early_pole_native_d2_exact_partition import prepare
from early_pole_native_d4_exact_partition import selected
from early_pole_native_d8_middle_weighted_run import context,finish

Q=[5e-6,8e-6]


def older_rows(root,mesh):
    with TemporaryDirectory() as tmp:
        x=Path(tmp)
        l,o,p,v,h,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',mesh)
        z,f=x/'d2-start.jsonl',x/'d2-full.jsonl'
        merge(o,l,p,z);merge(z,v,h,f)
        selected(root,mesh,x,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
        return [[r for r in read(j) if Q[0]<=r['bounds'][0] and r['bounds'][1]<=Q[1]]
                for j in (f,x/f'full-{mesh}.jsonl')]


def old_means(root,level,rows):
    a=np.asarray([x['bounds'] for x in rows])
    if (a.shape!=({2:10,4:24}[level],2) or a[0,0]!=Q[0] or a[-1,1]!=Q[1] or
        not np.array_equal(a[:-1,1],a[1:,0])):
        raise ArithmeticError('Require older exact contiguous middle aperture')
    card,_=read_card(root/f'early-pole-cell-endpoint-fine-d{level}-x05-state-{DATE}.json.gz')
    S=CellChart(load('fine')[0],SPECS['fine'],level,card['reference_x'])
    F=np.asarray(card['endpoint_occupation'])[address(S.ds.ed,a)]
    V=np.asarray([t['coeff'] for t in rows])
    mass=rows[0]['scalar_mass']
    gross=V[:,0,:2]
    excess=V[:,2,:2]
    if np.min(F)<=0 or np.any(V[:,:,:2]<=0) or np.max(abs((mass*V[:,0]+V[:,2])/V[:,1]-1.))>4e-13:
        raise ArithmeticError('Older matched positively weighted ledger did not close')
    result=[]
    for y in (gross,gross/np.c_[1.+F,F]):
        z=[]
        for i in range(2):
            B=conditional_q(a,gross[:,i],excess[:,i],mass)
            p=y[:,i]/fsum(y[:,i])
            z.append([fsum(p*b) for b in B.T])
        result.append(z)
    return result


def direct(root,scratch,mesh,accepted):
    (meta,edges,X,F,_),r=context(root,mesh)
    mass=meta['scalar_mass']
    path=scratch/f'mesh{mesh}'
    da=[]
    dc=[]
    W=[]
    for j in r['exact_clipped_panel_ids']:
        f=F[address(X,[edges[j:j+2]])[0]]
        for i in range(meta['mesh'][0]):
            name=f'upper-{j:03d}-{i:02d}.json'
            raw=(path/name).read_bytes()
            if hashlib.sha256(raw).hexdigest()!=accepted['node_file_sha256'][mesh-1][name]:
                raise ArithmeticError('Expected exact paired accepted middle node')
            p=json.loads(raw)['record']
            q,z=p['contract']['q'],p['contract']['weight']
            A,B,C=p['angle']
            E=np.hypot(q,mass)
            scale=z*q*q/E
            a=scale*np.asarray([A,B])
            c=a*[1+f,f]
            da.append([*a,*(q*a)])
            dc.append([*c,*(q*c)])
            W.append(scale*np.outer([1.,E,q*q/(E+mass)],[(1.+f)*A,f*B,A+f*C]))
    W=np.asarray(W)
    V=np.array([[fsum(W[:,i,j]) for j in range(3)] for i in range(3)])
    if np.max(abs(V/accepted['weighted_moments_both_D8_meshes'][mesh-1]-1.))>5e-13:
        raise ArithmeticError('Retained D8 moments independently reclose')
    out=[]
    for z in (dc,da):
        a,b,c,d=map(fsum,np.asarray(z).T)
        row=[c/a,d/b]
        if not all(Q[0]<y<Q[1] for y in row):
            raise ArithmeticError('Direct middle first momentum left its support')
        out.append([[x*(1-3e-13),x*(1+3e-13)] for x in row])
    return out


def difference(a,b):
    return [a[0]-b[1], a[1]-b[0]]


def run(root,scratch,accepted_path):
    buf=accepted_path.read_bytes()
    a=json.loads(buf)
    if json.loads(json.dumps(finish(root,scratch),allow_nan=False))!=a:
        raise ArithmeticError('The original exact middle acceptance is compulsory')
    z=[]
    for k in (1,2):
        old=[old_means(root,l,x) for l,x in zip((2,4),older_rows(root,k),strict=True)]
        y=direct(root,scratch,k,a)
        ranks=[]
        for measure in (0,1):
            row=[]
            for channel in (0,1):
                b,c,d=[x[measure][channel] for x in (*old,y)]
                row.append(dict(D2=b,D4=c,D8=d,D4_minus_D2=difference(c,b),
                                D8_minus_D4=difference(d,c),first_minus_second_increment=
                                [2*c[0]-b[1]-d[1],2*c[1]-b[0]-d[0]]))
            ranks.append(row)
        z.append(ranks)
    out=[]
    K=('D2','D4','D8','D4_minus_D2','D8_minus_D4','first_minus_second_increment')
    for i in (0,1):
        a=[]
        for j in (0,1):
            a.append({k:[min(x[i][j][k][0] for x in z),max(x[i][j][k][1] for x in z)] for k in K})
        out.append(a)
    return dict(q=Q,measure_order=['weighted','scalar_factors_removed'],process_order=['forward','inverse'],
                both_mesh_hull=out,by_mesh=z,accepted_middle_receipt_sha256=hashlib.sha256(buf).hexdigest(),
                scope='Matched middle normalized gross-measure means only. D8 direct nodes; older means enclosed from centered moments, not assumed intrapanel shapes or a continuum error.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','scratch','accepted_path'):
        p.add_argument(k,type=Path)
    a=p.parse_args();print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
