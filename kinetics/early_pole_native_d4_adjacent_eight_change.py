"""Locate strict panel sign changes in the older D4 chart across q=8e-6."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from early_pole_native_d8_8to10_joined_companion import older_rows as higher
from early_pole_native_d8_middle_first_q import older_rows as middle
from early_pole_native_d8_panel_sign_ledger import show,shared_flip_windows
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import DATE,CellChart,SPECS,load,read

MIDDLE='cbabe97ba1e68457d285fac9831c7eb3920ce5b141a21dab93c0878ef1256e51'
HIGHER='42bd6214d346c40ae2a2643a8b366658d5e5dad2d6464824f4bd2639ee59ace1'


def run(root,above):
    a=(root/f'early-pole-native-d8-middle-signed-comparison-{DATE}.json').read_bytes()
    b=above.read_bytes()
    if [sha256(t).hexdigest() for t in (a,b)]!=[MIDDLE,HIGHER]:
        raise ArithmeticError('Use only the complete previously accepted older comparison receipts')
    A,B=map(json.loads,(a,b))
    n=F(B['fixed_occupation'])
    if A['q']!=[5e-6,8e-6] or B['aperture']!=[8e-6,1e-5] or A['held_photon_occupation']!=float(n):
        raise ArithmeticError('Common exact held occupation, both adjacent apertures required')
    result=[]
    for k in (2,4):
        i=k//2-1
        card,_=read(root/f'early-pole-cell-endpoint-fine-d{k}-x05-state-{DATE}.json.gz')
        G=CellChart(load('fine')[0],SPECS['fine'],k,card['reference_x']).ds.ed
        cur=[]
        for m in (1,2):
            lower0=middle(root,m)[i]
            higher0,nh=higher(root,m)
            if nh!=float(n):
                raise ArithmeticError('Same held occupation on the archived older tables')
            h=higher0[i]
            u=[(x['bounds'],x['coeff']) for x in lower0+h]
            E=[tuple(x[0]) for x in u]
            R=np.array([x[1] for x in u])
            if E[0][0]!=5e-6 or E[-1][1]!=1e-5 or tuple(lower0[-1]['bounds'])[1]!=8e-6 or len(lower0)!={2:10,4:24}[k]:
                raise ArithmeticError('No support may enter beyond the exact old paired apertures')
            cur.append((E,R,len(lower0)))
        (Q,L,u),(P,H,v)=cur
        if P!=Q or u!=v:
            raise ArithmeticError('Only identical exact observed support between comparison meshes')
        low=show(Q[:u],L[:u],H[:u],n)
        high=show(Q[u:],L[u:],H[u:],n)
        def agree(a,b):
            return max(a[0],b[0])<=min(a[1],b[1])
        for i,(q0,q1) in enumerate(zip(low,high,strict=True)):
            if k==4 and not agree(q0['summed_paired_bounds'],A['comparisons'][i]['held_net_D4']):
                raise ArithmeticError('Both complete older middle weighted comparisons must reclose')
            if not agree(q1['summed_paired_bounds'],B['levels'][k//2-1]['observed_per_moment'][i]['held_net_bounds']):
                raise ArithmeticError('Both complete older above-eight weighted comparisons must reclose')
        whole=show(Q,L,H,n)
        I=list(map(int,address(G,Q)))
        result.append(dict(level=k,by_half_signs=[[t['sign'] for t in hh] for hh in (low,high)],
                           inside_joined_band_panel_counts=[t['counts'] for t in whole],
                           ordered_local_sign_blocks_by_moment=[t['ordered_strict_panel_sign_blocks'] for t in whole],
                           adjacent_shared_windows=shared_flip_windows(L,H,Q,I,n)))
    return dict(q=[5e-6,1e-5],exact_partition_boundary=8e-6,common_held_n=float(n),old_chart_levels=result,
                sampled_scope='Exact paired finite panels only, no within-panel pointwise transition or continuum root.',
                middle_sha256=MIDDLE,higher_sha256=HIGHER)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('above',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
