"""Matched q-first finite dynamics against independently split and stock angle controls."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model
from one_to_two_partial_burst_control import daughter_seed

ANGLE='59feec6674411a2d76c94ddbbd3b897205fe9e582c3b967bc4aa7b78f49d327e'


def load(p,digest=None):
    x=p.read_bytes()
    b=gzip.decompress(x) if p.suffix=='.gz' else x
    h=sha256(b).hexdigest()
    if digest is not None and h!=digest:
        raise ArithmeticError('Exact accepted angle comparator required')
    return json.loads(b),h


def run(root,geom,angle,packed=False):
    a,_=load(angle,ANGLE)
    k=model(2)
    n=k.nq
    seed=daughter_seed(k,.99)
    out=[]
    for o in (1,2,3):
        q,d=load(geom/f'q-first-geometry-g2-order{o}-2026-11-28.json')
        s=[]
        for j in (4000,8000):
            p=root/(f'order{o}-n{j}.json'+('.gz' if packed else ''))
            w,h=load(p)
            z=w['flow']; y=np.asarray(z['terminal_state'])
            if w['geometry']!=q or (z['grid_index'],z['seed'],z['tGamma'],z['n_steps'])!=(2,.99,.01,j):
                raise ArithmeticError('Exact admitted static geometry and identical dynamic controls required')
            if y.shape!=(2*n,) or y.min()<0 or max(y[n:])>1 or not np.isfinite(y).all():
                raise ArithmeticError('Physical final accepted state required')
            parents=float(np.dot(k.phi_volume,y[:n]))
            inc=float(np.dot(k.chi_volume,y[n:]-seed))
            rel=abs(parents-inc)/max(parents,1e-100)
            if (abs(parents/z['n_generated']-1)>2e-14 or max(rel,z['relative_energy_reclosure'])>2e-8):
                raise ArithmeticError('Independent terminal count or reported energy ledger failed')
            s.append(dict(steps=j,generated=parents,cold_shell_mean_fraction=z['cold_fraction'],
                          mean_q=z['scalar_mean_q'],relative_gross_energy_limited=z['integrated_gross_energy_removed_fraction'],
                          raw_sha256=h))
        m=s[-1]['generated']
        v=a['curves']
        out.append(dict(order=o,source_geometry_sha256=d,sampled_events=q['events'],clocks=s,
                        relative_time_spread=abs(s[0]['generated']/m-1),
                        fraction_of_split240=m/v[-1]['clocks'][-1]['generated'],
                        fraction_of_global120=m/v[0]['clocks'][-1]['generated']))
    return dict(scope='Independent finite q/E check at tGamma=.01 and original G180 receiving chart; no later prediction.',
                xi=.99,tGamma=.01,exact_angle_source_sha256=ANGLE,comparisons=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('root','geom','angle'):p.add_argument(key,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
