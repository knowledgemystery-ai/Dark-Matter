"""Optional exact D2/D4 reference, downstream of the original D8 central gate."""
import argparse
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from early_pole_endpoint_cold_targeted_patch_join import merge
from early_pole_endpoint_continuum_cold_band_pilot import D8_CENTRAL_COLD_BAND
from early_pole_endpoint_continuum_cold_band_receipt import read
from early_pole_endpoint_fine_d8_central_cold_receipt import run as stock_gate
from early_pole_native_cold_exact_paired_bands import run as matched
from early_pole_native_d2_exact_partition import DATE,prepare
from early_pole_native_d4_exact_partition import selected,totals

STOCK_COLUMNS = frozenset(('bounds','coeff','d8_central_cold_q_span','d8_central_cold_state_sha256',
                           'grid','mesh','omega','panel','residue','scalar_mass','time_x','total'))
ORIGINAL_SUBBAND_SHA = '6a5b61404351598840849795d1c9df36a5a8f14b6ec9264d7bc6c4fe223855c1'


def h(b):
    return hashlib.sha256(b).hexdigest()


def bounds_of_own_number_neutral(A):
    a=np.asarray(A)
    if a.ndim!=4 or a.shape[0]!=2 or a.shape[2:]!=(3,3) or np.min(a)<=0. or not np.isfinite(a).all():
        raise ArithmeticError('Both complete retained positive quadratures are required')
    lo,hi=a.min(axis=0),a.max(axis=0)
    U,V=list(map(totals,(lo,hi)))
    roots=[(U[:,1]/V[:,2]).tolist(),(V[:,1]/U[:,2]).tolist()]
    x,y=roots[0][0],roots[1][0]
    C=[fsum(x*lo[:,2,2]-hi[:,2,1]),fsum(y*hi[:,2,2]-lo[:,2,1])]
    return dict(moment_names=['number','energy','centered_energy'],root_lower_upper=roots,
                centered_net_at_own_number_root_box=C)


def fixed(A,n):
    a=np.asarray(A)
    lo,hi=a.min(axis=0),a.max(axis=0)
    x=[fsum(n*lo[:,0,2]-hi[:,0,1]),fsum(n*hi[:,0,2]-lo[:,0,1])]
    M=[totals(z).tolist() for z in (lo,hi)]
    return dict(number_net_at_common_n_box=x,observed_sign=int(x[0]>0.)-int(x[1]<0.),moment_low_high=M)


def baselines(root):
    two,four=[],[]
    p=root/f'early-pole-native-cold-exact-paired-bands-{DATE}.json'
    raw=p.read_bytes()
    R=json.loads(raw)
    if matched(root)!=R:
        raise ArithmeticError('Both admitted exact apertures must replay')
    n=R['held_occupation']
    l,u=D8_CENTRAL_COLD_BAND
    for m in (1,2):
        with TemporaryDirectory() as d:
            w=Path(d)
            L,O,Q,B,H,n0=prepare(root,root/f'd2-exact-partition-patches-{DATE}',m)
            if n!=n0:
                raise ArithmeticError('Preserve the original held diagnostic')
            A,F=w/'start',w/'end'
            merge(O,L,Q,A)
            merge(A,B,H,F)
            r=[x for x in read(F) if l<=x['bounds'][0] and x['bounds'][1]<=u]
            if not r or (r[0]['bounds'][0],r[-1]['bounds'][1])!=(l,u):
                raise ArithmeticError('D2 central exact patch changed')
            two.append(np.array([x['coeff'] for x in r]))
            four.append(selected(root,m,w,n,root/f'cold-lowest-exact-aperture-patches-{DATE}')[0][1])
    return two,four,n,h(raw)


def exact_stock_fields(rows):
    if not rows or any(set(r)!=STOCK_COLUMNS for r in rows):
        raise ArithmeticError('Only original stock fields are allowed in the D8 central ledger')
    return np.array([r['coeff'] for r in rows])


def run(root,raw):
    p=root/f'early-pole-fine-d4-cold-subband-enclosure-{DATE}.json'
    if h(p.read_bytes())!=ORIGINAL_SUBBAND_SHA:
        raise ArithmeticError('Use the immutable predeclared D8 gate reference')
    d8=root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz'
    T=stock_gate(d8,p,raw)
    U,V,n,d=baselines(root)
    if n!=T['held_photon_occupation']:
        raise ArithmeticError('The original D8 gate must use the same held n')
    W=[exact_stock_fields(read(f)) for f in raw]
    B=[dict(level=k,**fixed(a,n),**bounds_of_own_number_neutral(a)) for a,k in zip((U,V,W),(2,4,8),strict=True)]
    a,b=map(np.asarray,(B[1]['moment_low_high'],B[2]['moment_low_high']))
    return dict(q=list(D8_CENTRAL_COLD_BAND),source_original_gate=T,charts=B,exact_paired_reference_sha256=d,
                D8_over_exact_D4_moment_low_high=[(b[0]/a[1]).tolist(),(b[1]/a[0]).tolist()],
                scope='Exact held central support comparison only after the unmodified original D8 gate; not full range, spatial limit, physical occupation or continuum error.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    p.add_argument('raw',type=Path,nargs=2)
    a=p.parse_args()
    print(json.dumps(run(a.root,a.raw),indent=2,allow_nan=False))
