"""Geometry only for the lowest exact native D8 comparison requested next."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import DATE,CellChart,SPECS,load,read
from early_pole_native_cold_lowest_exact_aperture import finish as older_finish
from early_pole_native_d8_upper_exact_d2d4_reference import plan as upper_plan

Q=[1e-6,3e-6]


def digest(b):
    return sha256(b).hexdigest()


def run(root):
    older=(root/f'early-pole-native-cold-lowest-exact-aperture-{DATE}.json').read_bytes()
    old=json.loads(older)
    if old['q']!=Q or older_finish(root,root/f'cold-lowest-exact-aperture-patches-{DATE}')!=old:
        raise ArithmeticError('Require the earlier exact same-occupation D2/D4 lower comparison')
    mid=(root/f'early-pole-native-d8-central-stock-{DATE}.json').read_bytes()
    higher=json.loads(mid)
    c,h=read(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    if higher['q'][0]!=Q[1] or higher['held_photon_occupation']!=old['held_occupation'] or higher['state_digest_uncompressed']!=h:
        raise ArithmeticError('Use the same central adjacent held chart')
    top=[stock(c,k,None,topology_only=True) for k in (1,2)]
    e=top[0]['edges']
    sha=digest(json.dumps(e,separators=(',',':')).encode())
    ref=upper_plan(root)
    if top[1]['edges']!=e or sha!=ref['topology_sha256'] or e[0]!=Q[0]:
        raise ArithmeticError('The exact full cold geometry must match the archived high D8 scope')
    cuts=[]
    if Q[1] not in e:
        (j,)=tuple(i for i,(x,y) in enumerate(zip(e[:-1],e[1:],strict=True)) if x<Q[1]<y)
        cuts=[[*e[j:j+1],Q[1],e[j+1]]]
    new=[stock(c,k,None,topology_only=True,splits=cuts,patch_only=True) if cuts else top[k-1] for k in (1,2)]
    v=new[0]['edges']
    s=len([x for x in v if x<Q[1]])
    if new[1]['edges']!=v or v[s]!=Q[1] or v[0]!=Q[0]:
        raise ArithmeticError('Do not extrapolate the final lower child')
    ids=list(range(s))
    d=CellChart(load('fine')[0],SPECS['fine'],8,c['reference_x'])
    a=address(d.ds.ed,[v[j:j+2] for j in ids])
    f=np.asarray(c['endpoint_occupation'])[a]
    if min(f)<=0 or not np.isfinite(f).all():
        raise ArithmeticError('Lower arithmetic must stay in positive individual scalar bins')
    i=min((j for j in ids[1:-1] if v[j:j+2] in [e[k:k+2] for k in range(len(e)-1)]),
          key=lambda j:abs((v[j]+v[j+1])/2-2e-6))
    return dict(scope='Exact prospective native D8 lowest aperture geometry, no new spin sums, sign, or continuation below the original cold start.',
                q=Q,held_n=old['held_occupation'],frozen_state_sha256=h,old_topology_sha256=sha,
                updated_topology_sha256=digest(json.dumps(v,separators=(',',':')).encode()),native_q3_cut_children=cuts,
                panel_ids=ids,radial_nodes_by_mesh=[4*s,8*s],coarse_canary_patch_id=i,
                coarse_canary_original_id=e.index(v[i]),coarse_canary_exact_q=v[i:i+2],
                scalar_bins_touched=sorted(set(map(int,a))),old_d2_d4_exact_sha256=digest(older),D8_central_exact_sha256=digest(mid))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
