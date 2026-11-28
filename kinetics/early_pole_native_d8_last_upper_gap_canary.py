"""One independent stock arithmetic check after the preceding band is admitted."""
import argparse
import fcntl
import json
from pathlib import Path

import numpy as np

from early_pole_endpoint_continuum_cold_band_pilot import run as stock
from early_pole_native_cold_bose_reweight import address
from early_pole_native_cold_cross_factors import (
    DATE, CellChart, SPECS, angle, load, native, read, transverse_real_pauli)
from early_pole_native_d8_8to10_weighted_run import finish as previous_finish
from early_pole_native_d8_last_upper_gap_plan import run as plan
from early_pole_native_d8_planned_upper_real import panel, digest
from finite_mass_qed_timelike_pole_angular_reference import radial

PLAN_SHA='da9479b07b27f8d24827c32ddb58d683fcb5ec6695d5437e9ebb60473bcabc8f'
CANARY_PANEL=152


def previous(root, previous_dir, receipt):
    a=receipt.read_bytes()
    z=json.loads(a)
    if z['q']!=[8e-6,1e-5] or z['maximum_D8_observed_paired_component_spread']>6e-5:
        raise ArithmeticError('The preceding band has not passed its unchanged published gate')
    if json.loads(json.dumps(previous_finish(root,previous_dir),allow_nan=False))!=z:
        raise ArithmeticError('Require exact original replay of the accepted preceding aperture')
    return digest(a)


def context(root,m,prior_hash):
    p=(root/f'early-pole-native-d8-last-upper-gap-plan-{DATE}.json').read_bytes()
    P=json.loads(p)
    if digest(p)!=PLAN_SHA or plan(root)!=P:
        raise ArithmeticError('Fully verified and frozen original final-gap geometry required')
    a,h=read(root/f'early-pole-cell-endpoint-fine-d8-x05-state-{DATE}.json.gz')
    T=stock(a,m,None,topology_only=True)
    e=T['edges']
    tags=dict((key,digest(json.dumps(e,separators=(',',':')).encode()) if key=='topology' else h)
              for key in ('state','topology'))
    if tags!={'state':P['D8_state_sha256'],'topology':P['exact_original_d8_topology_sha256']}:
        raise ArithmeticError('Exact stock topology and states must remain fixed')
    ids=P['D8_native_panel_ids']
    if e[ids[0]:ids[-1]+2]!=P['D8_native_edges']:
        raise ArithmeticError('No panel can cross the frozen endpoints')
    f=CellChart(load('fine')[0],SPECS['fine'],8,a['reference_x'])
    c=native(root,8)
    if c['card_hash']!=h or any(c[k]!=T[k] for k in ('scalar_mass','omega','residue')):
        raise ArithmeticError('Reconstructed fixed pole must agree exactly with stock')
    occ=np.asarray(a['endpoint_occupation'][:f.ns])
    I=address(f.ds.ed, [e[j:j+2] for j in ids])
    if min(occ[I])<=0 or not np.isfinite(occ[I]).all():
        raise ArithmeticError('Require positive, finite occupied scalar bins for every selected panel')
    src=[Path(__file__),*[Path(z.__code__.co_filename) for z in
                          (stock,plan,native,previous_finish,panel,angle,radial,transverse_real_pauli)]]
    m1=dict(**{k:v for k,v in T.items() if k!='edges'},
            exact_scope='D8-last-upper-gap-only',plan_sha256=PLAN_SHA,
            topology_sha256=tags['topology'],state_sha256=h,
            accepted_preceding_8to10_sha256=prior_hash,mirror_azimuth=True,
            source_sha256_by_module={z.name:digest(z.read_bytes()) for z in src})
    return a,T,(m1,e,f.ds.ed,occ,c),ids


def canary(root,scratch,previous_dir,receipt,allow_compute):
    h=previous(root,previous_dir,receipt)
    a,T,C,ids=context(root,1,h)
    j=CANARY_PANEL
    if j not in ids[1:-1]:
        raise ArithmeticError('Test an ordinary independent interior panel only')
    scratch.mkdir(exist_ok=True,parents=True)
    with (scratch/'canary.lock').open('a+b') as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        line=scratch/'stock-linear.jsonl'
        if allow_compute:
            stock(a,1,line,panel_indices=[j])
        b=line.read_bytes()
        ref=json.loads(b)
        if ({k:v for k,v in ref.items() if k not in ('panel','bounds','coeff')}
                !={k:v for k,v in T.items() if k!='edges'} or ref['panel']!=j or ref['bounds']!=T['edges'][j:j+2]):
            raise ArithmeticError('Exact independent stock canary metadata required')
        z,_=panel(root,1,scratch,j,C,allow_compute)
        p=np.asarray(ref['coeff'])
        err=float(np.max(abs(z/p-1.)))
        if np.min([p,z])<=0 or not np.isfinite(err) or err>2e-12:
            raise ArithmeticError('Independent coarse stock and reflected real arithmetic did not agree')
        return dict(panel=j, q=ref['bounds'], stock_sha256=digest(b),contract=C[0],
                    independent_stock_coefficients=p.tolist(),real_pauli_coefficients=z.tolist(),difference=err,
                    real_node_sha256={t.name:digest(t.read_bytes()) for t in sorted(scratch.glob(f'upper-{j:03d}-*.json'))},
                    scope='One predeclared coarse panel only, not the complete final aperture.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('root','scratch','previous_dir','receipt'):
        p.add_argument(name,type=Path)
    p.add_argument('--allow-compute',action='store_true')
    a=p.parse_args(); print(json.dumps(canary(**vars(a)),indent=2,allow_nan=False))
