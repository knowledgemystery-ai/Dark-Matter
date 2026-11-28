"""Extend the held comparison to controlled variation inside every shared interval."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_native_cold_common_profile_order import shared_edges,run as flat_profile
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import selected,totals


def caps(a,e):
    T=np.asarray(a)
    if (T.shape!=(2,2,len(e)-1,3,2) or np.any(T<=0.) or np.any(np.diff(e)<=0.)
            or not np.isfinite(T).all()):
        raise ArithmeticError('Need both positive forward and inverse measures on all shared intervals')
    lo,hi=T.min(axis=0),T.max(axis=0)
    F2,B2=hi[0,:,:,0],lo[0,:,:,1]
    F4,B4=lo[1,:,:,0],hi[1,:,:,1]
    r=(F4+B2)/(F2+B4)
    if np.any(r<=1.) or np.any(F4-r*B4<=0.):
        raise ArithmeticError('Uniform ordering insufficient for even a small intrabin contrast')
    def lower_bound_fraction(rho):
        return 1.-np.max((rho*F2-B2)/(F4-rho*B4),axis=0)
    cap=r.min(axis=0)
    c=1.+.9*(cap-1.)
    U=lower_bound_fraction(c)
    if np.any(U<=0.):
        raise ArithmeticError('Need positive margin at 90% of the certified headroom')
    return dict(per_interval_maximum_contrast_by_moment=r.tolist(),
                uniform_maximum_contrast_by_moment=cap.tolist(),
                limiting_interval_for_uniform_contrast=np.argmin(r,axis=0).tolist(),
                sufficient_absolute_log_Lipschitz_by_moment=np.min(np.log(r)/np.diff(e)[:,None],axis=0).tolist(),
                limiting_interval_for_absolute_log_Lipschitz=np.argmin(np.log(r)/np.diff(e)[:,None],axis=0).tolist(),
                sufficient_log_momentum_elasticity_by_moment=np.min(np.log(r)/np.diff(np.log(e))[:,None],axis=0).tolist(),
                d2_gross_inverse_loss_lower_when_d4_nonpositive_at_90percent_headroom=U.tolist())


def table(path,e):
    z=read(path)
    q=np.array([v['bounds'] for v in z])
    a=np.array([v['coeff'] for v in z])
    m=[(q[:,0]>=lo)&(q[:,1]<=hi) for lo,hi in zip(e[:-1],e[1:],strict=True)]
    if not np.all(np.sum(m,axis=0)==1):
        raise ArithmeticError('Use each admitted exact panel once')
    X=np.array([totals(a[b]) for b in m])
    B=np.array([fsum(X[:,k,1]) for k in range(3)])
    return X[:,:,:2]/B[None,:,None]


def run(root):
    p=root/f'early-pole-native-cold-common-profile-order-{DATE}.json'
    b=p.read_bytes()
    J=json.loads(b)
    if flat_profile(root)!=J:
        raise ArithmeticError('Previous exact flat-profile ordering must reproduce')
    e=J['shared_edges']
    out=[]
    for m in (1,2):
        with TemporaryDirectory() as t:
            w=Path(t)
            L,O,Q,B,H,n=prepare(root,root/f'd2-exact-partition-patches-{DATE}',m)
            A,F=w/'2-low',w/'2-full'
            merge(O,L,Q,A)
            merge(A,B,H,F)
            selected(root,m,w,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')
            paths=[F,w/f'full-{m}.jsonl']
            if shared_edges([read(p) for p in paths])!=e:
                raise ArithmeticError('Require exactly the archived shared supports')
            out.append([table(p,e) for p in paths])
    n=caps(out,e)
    return dict(exact_flat_profile_receipt_sha256=hashlib.sha256(b).hexdigest(),shared_edges=e,
                moment_order=J['rows'],bounds=n,
                scope='Sufficient arbitrary intrabin test-profile envelope on both held numerical measures. It uses separate positive forward/inverse terms, not pointwise slope positivity or a continuum quadrature error estimate; no physical occupation.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
