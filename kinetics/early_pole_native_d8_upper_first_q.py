"""Use complete archived D8 nodes to measure the upper first q moment."""
import argparse
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_mean_from_centered_energy import conditional_q
from early_pole_native_d8_planned_upper_real import context,reduce,digest,wire
from early_pole_native_d8_upper_checkpoint_pack import unpack
from early_pole_native_d8_upper_exact_d2d4_reference import DATE,Q,prep,convert,finish


def earlier(root,k,m):
    p=root/f'd8-upper-exact-d2d4-patches-{DATE}'
    s,e,f,C=prep(root,p,k,m)
    with TemporaryDirectory() as t:
        out=Path(t)/'joined.jsonl'
        merge(e,f,C,out)
        r=[z for z in read(out) if Q[0]<=z['bounds'][0]<z['bounds'][1]<=Q[1]]
    x=np.array([z['bounds'] for z in r])
    A,B=convert(s,k,r)
    ans=[]
    for V in (A,B):
        W=[]
        for c in (0,1):
            a,u=V[:,0,c],V[:,2,c]
            q=conditional_q(x,a,u,C['scalar_mass'])
            W.append([fsum(a*h)/fsum(a) for h in q.T])
        ans.append(W)
    return ans


def direct(root,w,m,z):
    M,e,scalar,f0,_=context(root,m)
    rows=[]
    for p in sorted((w/f'mesh{m}').glob('upper-*.json')):
        R=json.loads(p.read_bytes())['record']
        C=R['contract']
        q=C['q'];x=C['weight'];mass=M['scalar_mass']
        j=address(scalar,[C['bounds']])[0]
        a,b,s=R['angle']
        f=f0[j]
        mu=x*q*q/np.hypot(mass,q)
        rows.append([q,mu*(1+f)*a,mu*f*b,mu*a,mu*b])
    A=np.array(rows)
    tot=np.array([fsum(v) for v in A[:,1:].T])
    old=np.r_[z['by_mesh_weighted_totals'][m-1][0][:2],z['by_mesh_raw_totals'][m-1][0][:2]]
    if np.max(abs(tot/old-1.))>3e-13:
        raise ArithmeticError('New first moments must reconstruct old gross number weights')
    mean=np.array([fsum(v*A[:,0]) for v in A[:,1:].T])/tot
    if not np.all((Q[0]<mean)&(mean<Q[1])):
        raise ArithmeticError('Expected strictly internal first momentum')
    # Negligible padding for same arithmetic only, not a continuum error claim.
    return np.c_[mean*(1-3e-14),mean*(1+3e-14)].reshape(2,2,2).tolist()


def run(root):
    old=root/f'early-pole-native-d8-upper-exact-d2d4-reference-{DATE}.json'
    result=root/f'early-pole-native-d8-planned-upper-real-{DATE}.json'
    p=root/f'd8-upper-exact-d2d4-patches-{DATE}'
    signed=json.loads(old.read_bytes())
    if finish(root,p)!=signed:
        raise ArithmeticError('Older exact saved upper baseline must replay')
    official=json.loads(result.read_bytes())
    output=[]
    with TemporaryDirectory() as t:
        w=Path(t)
        for m in (1,2):
            unpack(root/f'd8-upper-native-real-mesh{m}-{DATE}.jsonl.gz',w/f'mesh{m}',m)
        z=reduce(root,w)
        if z!=official:
            raise ArithmeticError('Original complete D8 frozen admission must replay before q means')
        for m in (1,2):
            output.append([earlier(root,k,m) for k in (2,4)]+[direct(root,w,m,z)])
    T=np.array(output)
    lo,hi=T[...,0].min(axis=0),T[...,1].max(axis=0)
    left,right=lo[1:]-hi[:-1],hi[1:]-lo[:-1]
    if np.any(left<=0.) or np.any(right[1]>=left[0]):
        raise ArithmeticError('Held monotone and smaller second mean increments not both resolved')
    return dict(q=Q,levels=[2,4,8],measure_order=['native_weighted','raw'],columns=['forward','inverse'],
                observed_mean_lo_hi=np.stack((lo,hi),axis=-1).tolist(),
                ladder_mean_increment_lo_hi=np.stack((left,right),axis=-1).tolist(),
                older_accepted_receipt_sha256=digest(old.read_bytes()),
                complete_upper_canonical_sha256=digest(wire(z)),
                scope='Exact held upper positive gross means on two observed meshes. D8 is a direct archived-node moment, D2/D4 use stored positive centered-energy bounds. No spatial convergence, full-band or physical occupation claim.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
