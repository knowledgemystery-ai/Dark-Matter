"""Independently audit each sign of the native charged-energy transfer bridge."""
import argparse
import json
from math import fsum
from pathlib import Path

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import panels,read,run as receipt


def split(raw,path,mass,omega):
    z=read(path)
    t=raw[3]
    C=np.asarray([r['number_scalar_energy_and_centered_coefficients'] for r in z])
    x=(omega-mass)*C[:,0]-C[:,2]
    if np.max(t[:,0]*t[:,1]<-1e-25):
        raise ArithmeticError('A native panel crosses the sign boundary')
    before=np.mean(t,axis=1)<0.
    if not np.any(before) or np.all(before):
        raise ArithmeticError('The bridge must include both signs')
    g=np.asarray([[fsum(f) for f in x[i].T] for i in (before,~before)])
    # Before the transfer zero the charged-energy weight is positive, after
    # it negative. Positivity is required of A,B, not of their difference D.
    if min(g[0,:2])<=0. or max(g[1,:2])>=0.:
        raise ArithmeticError('Grouped gross charge energy has the wrong transfer sign')
    recon=g[0]+g[1]
    err=float(np.max(abs(recon-raw[2])/np.maximum(abs(g).sum(axis=0),1e-65)))
    if err>2e-13:
        raise ArithmeticError('Grouped and independently centered transfer ledgers disagree')
    cuts=[row['limits'][1] for row,mask in zip(z,before,strict=True) if mask]
    if not np.all(before[:len(cuts)]) or abs(np.hypot(cuts[-1],mass)/omega-1.)>3e-14:
        raise ArithmeticError('Sign groups are not contiguous at the declared scalar crossing')
    return g,err,[int(np.sum(before)),int(np.sum(~before))],cuts[-1]


def run(root,cold,grid):
    b,=receipt(root,cold,'transfer-bridge',[0,1],'.gz',(grid,))
    omega,mass=b['omega'],b['m']
    a=[]
    for k in (0,1):
        f=root/f'{grid}-transfer-bridge-{k}.jsonl.gz'
        a.append(split(panels(f,grid,'transfer-bridge',k,omega,mass),f,mass,omega))
    (u,d,p,q),(v,e,r,s)=a
    if p!=r or q!=s:
        raise ArithmeticError('Independent quadratures do not preserve the transfer sign cut')
    scale=np.maximum(np.maximum(abs(u),abs(v)),1e-65)
    err=float(np.max(abs(u-v)/scale))
    if err>3e-5:
        raise ArithmeticError(('One transfer sign has not independently resolved',err))
    w=np.sum(v,axis=0)
    return dict(grid=grid,band=b['scope'],pole=omega,scalar_mass=mass,zero_transfer_q=s,
                negative_t_and_positive_t_panel_counts=r,columns=['A','B','A_minus_B'],
                signed_charged_energy_by_kinematic_transfer_sign=v.tolist(),
                total_charged_energy=w.tolist(),max_mesh_drift_by_sign=err,
                maximum_partition_closure_defect=max(d,e),
                cancellation_ratio_by_column=(np.sum(abs(v),axis=0)/np.maximum(abs(w),1e-65)).tolist(),
                scope='Separately validated transfer signs on one fixed native pole and bridge only. No missing ranges or bath evolution assumed.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--cold',type=Path,required=True)
    p.add_argument('--grid',choices=('fine','third'),required=True)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.cold,a.grid),indent=2,allow_nan=False))
