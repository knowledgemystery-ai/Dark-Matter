"""Independent real/stock arithmetic on a frozen original lower band panel."""
import argparse
import fcntl
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_native_cold_cross_factors import (
    CellChart,DATE,SPECS,angle,load,native,read,transverse_real_pauli)
from early_pole_native_d8_lowest_geometry_plan import run as geometry
from early_pole_native_d8_planned_upper_real import panel
from finite_mass_qed_timelike_pole_angular_reference import radial

PLAN='171123e1e75731d425a773bad078c3fc0ea062d55d0c5e3703bff6b54d7d4b22'
JOIN='5716987fcea786b92fcbb72b434a482603b9c1212fafa9d30cf911fa7a2dfaeb'


def h(b):
    return sha256(b).hexdigest()


def run(root,plan,prior,scratch,compute=False):
    b=plan.read_bytes()
    p=json.loads(b)
    s=prior.read_bytes()
    if h(b)!=PLAN or h(s)!=JOIN or geometry(root)!=p:
        raise ArithmeticError('Use both complete previously joined chart and prospective lower contract')
    c,digest=read(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    old=stock(c,1,None,topology_only=True)
    e=old['edges']
    hh=h(json.dumps(e,separators=(',',':')).encode())
    j=p['coarse_canary_original_id']
    if digest!=p['frozen_state_sha256'] or hh!=p['old_topology_sha256'] or e[j:j+2]!=p['coarse_canary_exact_q']:
        raise ArithmeticError('Do not change the selected original ordinary exact lower panel')
    H=CellChart(load('fine')[0],SPECS['fine'],8,c['reference_x'])
    charged=native(root,8)
    if charged['card_hash']!=digest or any(charged[k]!=old[k] for k in ('scalar_mass','omega','residue')):
        raise ArithmeticError('Independent native root and stock pole must agree exactly')
    occ=np.asarray(c['endpoint_occupation'][:H.ns])
    methods=[Path(__file__),*[Path(f.__code__.co_filename) for f in (stock,geometry,native,angle,transverse_real_pauli,radial,panel)]]
    meta=dict(**{k:v for k,v in old.items() if k!='edges'},exact_scope='D8-lowest-coarse-single-canary',
              held_prior_join_sha256=JOIN,external_lowest_plan_sha256=PLAN,
              state_sha256=digest,topology_sha256=hh,
              source_sha256_by_module={p.name:h(p.read_bytes()) for p in methods})
    C=(meta,e,H.ds.ed,occ,charged)
    scratch.mkdir(parents=True,exist_ok=True)
    with (scratch/'canary.lock').open('a+b') as g:
        fcntl.flock(g.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        name=scratch/'stock-linear.jsonl'
        if compute:
            stock(c,1,name,panel_indices=[j])
        t=name.read_bytes()
        r=json.loads(t)
        if (r['panel']!=j or r['bounds']!=e[j:j+2] or
            {k:v for k,v in r.items() if k not in ('panel','bounds','coeff')}
                !={k:v for k,v in old.items() if k!='edges'}):
            raise ArithmeticError('Use only the exact independent stock lower canary')
        z,_=panel(root,1,scratch,j,C,compute)
        y=np.asarray(r['coeff'])
        spread=float(np.max(abs(z/y-1.)))
        if np.min([z,y])<=0 or not np.isfinite(spread) or spread>2e-12:
            raise ArithmeticError(('Unchanged observed arithmetic gate failed',spread))
        return dict(scope='One exact independent coarse panel only. No accepted lowest full mesh, sign, or extended continuum claim.',
                    original_panel=j,bounds=e[j:j+2],paired_stock_real_relative_difference=spread,
                    static_original_stock_sha256=h(t),matching_real_sha256={p.name:h(p.read_bytes()) for p in sorted(scratch.glob(f'upper-{j:03d}-*.json'))},
                    by_coefficient_original_stock=y.tolist(),by_coefficient_candidate_real=z.tolist(),exact_contract=meta)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','plan','prior','scratch'):
        p.add_argument(k,type=Path)
    p.add_argument('--compute',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
