"""Freeze the missing D8 middle aperture from geometry, not incomplete rates."""
import argparse
import hashlib
import json
from pathlib import Path

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_native_cold_cross_factors import DATE,read
from early_pole_native_d8_upper_edge_coarse_check import PLAN_HASH


def ch(b):
    return hashlib.sha256(b).hexdigest()


Q=[5e-6,8e-6]
TARGET=92
TAG='3fdf9924e6bce5ddbc382eb86ec5a7f1b87820af21519edacae7ea530112d2ed'


def run(root):
    upper,central,comparison,old=[(root/f'early-pole-native-{x}-{DATE}.json').read_bytes()
        for x in ('d8-raw-band-plan','d8-central-stock','d8-upper-exact-comparison','d4-clipped-next-band')]
    A,B,C,D=map(json.loads,(upper,central,comparison,old))
    s,h=read(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    if (ch(upper)!=PLAN_HASH or h!=TAG or h!=B['state_digest_uncompressed'] or C['q']!=A['planned']['span']
        or B['q'][1]!=Q[0] or not Q[1]<C['q'][0] or D['q']!=Q or D['diagnostic_occupation']!=B['held_photon_occupation']):
        raise ArithmeticError('Expected both closed disjoint D8 gates and exact D4 middle held reference')
    U,V=[stock(s,m,None,topology_only=True) for m in (1,2)]
    e=V['edges']
    digest=ch(json.dumps(e,separators=(',',':')).encode())
    if e!=U['edges'] or digest!=A['topology_sha256']:
        raise ArithmeticError('Expected the same unchanged full D8 native topology')
    original=[i for i,(a,b) in enumerate(zip(e[:-1],e[1:],strict=True)) if a<Q[1] and b>Q[0]]
    if original!=list(range(68,120)):
        raise ArithmeticError('Preserve the 52 preregistered hosts')
    a,b=original[0],original[-1]
    splits=[[e[a],Q[0],e[a+1]],[e[b],Q[1],e[b+1]]]
    # Use the stock geometry routine to install both ends without rerunning
    # the two outside pieces or relabeling any existing ledgers.
    T=stock(s,1,None,topology_only=True,splits=splits,patch_only=True)
    Z=T['edges']
    keep=[i for i,(a,b) in enumerate(zip(Z[:-1],Z[1:],strict=True)) if Q[0]<=a<b<=Q[1]]
    if len(keep)!=52 or Z[keep[0]]!=Q[0] or Z[keep[-1]+1]!=Q[1] or not Q[0]<e[TARGET]<6.5e-6<e[TARGET+1]<Q[1]:
        raise ArithmeticError('Exact selected faces or independent ordinary-point canary changed')
    return dict(q=Q,original_full_topology_sha256=digest,state_sha256=h,stock_full_original_panels=original,
                installed_new_cuts=splits,new_full_topology_sha256=ch(json.dumps(Z,separators=(',',':')).encode()),
                exact_clipped_panel_ids=keep,coarse_stock_canary_original_id=TARGET,
                coarse_canary_original_bounds=e[TARGET:TARGET+2],
                held_occupation=B['held_photon_occupation'],exact_D4_prior_number_net_box=D['two_mesh_coefficient_box_net'],
                prior_receipt_sha256=[ch(k) for k in (upper,central,comparison,old)],
                scope='Geometry-only prospective middle separately from both accepted D8 apertures; no middle rate or sign measured.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
