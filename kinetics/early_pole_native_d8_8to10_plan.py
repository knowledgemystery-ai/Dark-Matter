"""Geometry-only D8 plan for the next exact older-chart comparison."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_native_cold_cross_factors import DATE,read
from early_pole_native_d8_upper_edge_coarse_check import PLAN_HASH

Q=[8e-6,1e-5]
D8_MIDDLE_SHA='98cdfcb03ab597b70dc7b5e80e7637406d322a9b29fe03b4c5df4bc11be05386'
D2_D4_SHA='3ecce5c04b8ba6bd93a91a7ea6cc890683c1fb25c2bce89bad146b2309900c8c'


def h(b):
    return sha256(b).hexdigest()


def run(root):
    a=(root/f'early-pole-native-d8-raw-band-plan-{DATE}.json').read_bytes()
    m=gzip.decompress((root/f'early-pole-native-d8-middle-weighted-only-{DATE}.json.gz').read_bytes())
    u=(root/f'early-pole-native-cold-exact-paired-bands-{DATE}.json').read_bytes()
    if [h(k) for k in (a,m,u)]!=[PLAN_HASH,D8_MIDDLE_SHA,D2_D4_SHA]:
        raise ArithmeticError('Use the frozen upper geometry and exactly admitted middle and older charts')
    p,M,U=map(json.loads,(a,m,u))
    (old,)=[t for t in U['rows'] if t['q']==Q]
    if M['q'][1]!=Q[0] or p['planned']['span'][0]<=Q[1] or M['n']!=U['held_occupation']:
        raise ArithmeticError('Do not overlap accepted middle or raw upper apertures')
    c,state=read(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    T,V=[stock(c,k,None,topology_only=True) for k in (1,2)]
    e=T['edges']
    oldhash=h(json.dumps(e,separators=(',',':')).encode())
    if V['edges']!=e or oldhash!=p['topology_sha256']:
        raise ArithmeticError('The exact original stock radial geometry changed')
    core=[k for k,(x,y) in enumerate(zip(e[:-1],e[1:],strict=True)) if x<Q[1] and y>Q[0]]
    bounds=[]
    for q in Q:
        if q not in e:
            (k,)=[i for i,(x,y) in enumerate(zip(e[:-1],e[1:],strict=True)) if x<q<y]
            bounds.append([e[k],q,e[k+1]])
    (j,)=[k for k in core if e[k]<9e-6<e[k+1]]
    if not Q[0]<e[j]<e[j+1]<Q[1]:
        raise ArithmeticError('Independent arithmetic canary must be an untouched interior host')
    A,B=[stock(c,k,None,topology_only=True,splits=bounds,patch_only=True) for k in (1,2)]
    s=A['edges']
    if s!=B['edges']:
        raise ArithmeticError('Both planned cuts must match stock')
    keep=[k for k,(x,y) in enumerate(zip(s[:-1],s[1:],strict=True)) if Q[0]<=x<y<=Q[1]]
    if s[keep[0]]!=Q[0] or s[keep[-1]+1]!=Q[1] or keep!=list(range(keep[0],keep[-1]+1)):
        raise ArithmeticError('Expected a complete exact contiguous planned aperture')
    return dict(q=Q,state_sha256=state,original_topology_sha256=oldhash,
                split_topology_sha256=h(json.dumps(s,separators=(',',':')).encode()),stock_host_panels=core,additional_exact_cuts=bounds,
                exact_clipped_panel_ids=keep,coarse_stock_canary_original_id=j,coarse_canary_original_bounds=e[j:j+2],
                held_occupation=M['n'],older_held_number_boxes=[old['net_box_D2'],old['net_box_D4']],
                scope='Geometry only, no new D8 rates. The interval [1e-5, upper aperture lower edge] stays unclaimed.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
