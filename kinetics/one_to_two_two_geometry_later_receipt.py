"""Keep one 0.02 clock continuation separate from the verified 0.01 comparisons."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model
from one_to_two_partial_burst_control import TIMES, daughter_seed
from one_to_two_partial_burst_receipt import load_case

Q='f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82'
S='59feec6674411a2d76c94ddbbd3b897205fe9e582c3b967bc4aa7b78f49d327e'


def exact(p,h):
    b=p.read_bytes()
    if sha256(b).hexdigest()!=h:raise ArithmeticError('Early canonical comparator changed')
    return json.loads(b)


def run(root,original,q,split,geometry,packed=False):
    c=exact(q,Q)
    d=exact(split,S)
    geom_q=json.loads((geometry/'q-first-geometry-g2-order2-2026-11-28.json').read_bytes())
    geom_a=d['curves'][2]
    early=(c['comparisons'][1]['clocks'][1]['generated'],geom_a['clocks'][1]['generated'])
    stuff=(geom_q,dict(geometry=geom_a['event_geometry'],static_gate=geom_a['static_gate']))
    n,k=180,model(2);initial=daughter_seed(k,.99)
    if k.nq!=n:raise ArithmeticError('Same original receiving shell count required')
    _,stock,stock_digest=load_case(original,2,3,False,True)
    before=stock['cases'][0]['times'][TIMES.index(.02)]
    out=[]
    for i,f in enumerate(('qE2','split240')):
        o=[]
        for stages in (8000,16000):
            p=root/(f'{f}-{stages}.json'+('.gz' if packed else ''))
            b=p.read_bytes();b=gzip.decompress(b) if packed else b
            j=json.loads(b);x=j['flow'];y=np.asarray(x['terminal_state'])
            if (j['family']!=f or j['static_receipt']!=stuff[i] or
                (x['grid_index'],x['seed'],x['n_steps'],x['tGamma'])!=(2,.99,stages,.02)):
                raise ArithmeticError('Same already verified production geometry and finite trajectory controls required')
            if y.shape!=(2*n,) or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all():
                raise ArithmeticError('A physical accepted complete terminal state must be observed')
            ny=float(np.dot(y[:n],k.phi_volume));dy=float(np.dot(y[n:]-initial,k.chi_volume))
            if abs(ny/x['n_generated']-1)>2e-14 or max(abs(ny-dy)/ny,x['relative_energy_reclosure'])>2e-8:
                raise ArithmeticError('Local paired moment gate failed')
            o.append(dict(steps=stages,n_generated=ny,cold_mean_shell_fraction=x['cold_fraction'],mean_q=x['scalar_mean_q'],
                          gross_energy_limited=x['integrated_gross_energy_removed_fraction'],
                          raw_sha256=sha256(b).hexdigest()))
        out.append(dict(case=f,earlier_matched_value=early[i],ratio_to_earlier=o[-1]['n_generated']/early[i],
                        relative_clock_change=abs(o[0]['n_generated']/o[1]['n_generated']-1),records=o))
    base=out[0]['records'][-1]['n_generated']; alt=out[1]['records'][-1]['n_generated']
    return dict(scope='Two independent finite geometries at same .02 fixed-bath age, not later times or cosmological production.',
                stock_reference_sha256=stock_digest,stock_old_generated_at_same_age=before['n_generated'],
                reference_q_sha256=Q,reference_angle_sha256=S,results=out,between_geometry_ratio=base/alt)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','original','q','split','geometry'):p.add_argument(k,type=Path)
    p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
