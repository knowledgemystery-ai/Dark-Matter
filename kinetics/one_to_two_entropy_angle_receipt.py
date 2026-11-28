"""Audit the fixed-geometry angular quadrature challenge and paired time steps."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

from one_to_two_entropy_split_angle import BASE_ORDERS, CUTS


def get(p,zipped):
    b=p.read_bytes()
    t=gzip.decompress(b) if zipped else b
    return json.loads(t),sha256(t).hexdigest()


def view(a,d):
    if a['grid_index']!=2 or a['seed']!=.99 or a['tGamma']!=.01 or len(a['terminal_state'])!=360:
        raise ArithmeticError('Use the same fixed geometry, source, seeded daughter and age')
    if max(a['paired_number_relative_error'],a['relative_energy_reclosure'])>2e-8:
        raise ArithmeticError('Finite energy and count gates are unchanged')
    return dict(steps=a['n_steps'],generated=a['n_generated'],cold_mean_shell_fraction=a['cold_fraction'],
                gross_energy_limited=a['integrated_gross_energy_removed_fraction'],raw_sha256=d)


def run(root,stock,packed=False):
    suff='.json.gz' if packed else '.json'
    x=[]
    for j in (4000,8000):
        a,h=get(stock/f'g2-s.99-n{j}-t.01{suff}',packed)
        if a['n_steps']!=j: raise ArithmeticError('Unexpected original angle clock')
        x.append(view(a,h))
    curves=[dict(angular='original_global_120',points=120,clocks=x)]
    base=None
    for i in (1,2):
        o=None;t=None;cases=[]
        for j in (4000,8000):
            a,d=get(root/f'refine{i}-{j}{suff}',packed)
            if a['z_angle_cuts']!=list(CUTS) or a['orders']!=[z*i for z in BASE_ORDERS]:
                raise ArithmeticError('Unexpected one-axis angular quadrature family')
            if base is None: base=a['baseline']
            if o is None:o=a['split']
            if t is None:t=a['static_gate']
            if base!=a['baseline'] or o!=a['split'] or t!=a['static_gate']:
                raise ArithmeticError('Read both clocks with one unchanged angular quadrature')
            if a['finite_flow']['n_steps']!=j: raise ArithmeticError('Unexpected composite angle clock')
            cases.append(view(a['finite_flow'],d))
        curves.append(dict(angular=f'split_refinement_{i}',points=sum(BASE_ORDERS)*i,clocks=cases,
                           event_geometry=o,static_gate=t))
    for q in curves:
        l,h=(u['generated'] for u in q['clocks'])
        q['relative_clock_spread']=abs(l/h-1)
        q['finest_over_global']=h/curves[0]['clocks'][1]['generated']
    return dict(scope='Only rest-frame decay angle quadrature rule changes on the same finite conservative model. Not a convergence or physical result.',
                original_geometry=base,curves=curves)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path);p.add_argument('stock',type=Path);p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
