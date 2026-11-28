"""Compare original and event-limited ξ=.99 trajectories at the same finite age."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model
from one_to_two_partial_burst_receipt import load_case
from one_to_two_partial_burst_control import STOCK, TIMES, daughter_seed


def run(root,stock_path,packed=False):
    result=[]
    for g in (0,1,2):
        k=model(g)
        n=k.nq
        lo,hi=k.edges[:-1],k.edges[1:]
        cold=np.maximum(np.minimum(hi,.1)**3-lo**3,0)/(hi**3-lo**3)
        s=TIMES.index(.01)
        case_name,raw,stock_hash=load_case(stock_path,g,3,False,packed)
        before=raw['cases'][0]['times'][s]
        ladder=[]
        for steps in (4000,8000):
            path=root/f'g{g}-s.99-n{steps}-t.01.json'
            if packed:path=path.with_suffix('.json.gz')
            b=path.read_bytes()
            v=gzip.decompress(b) if packed else b
            x=json.loads(v)
            y=np.asarray(x['terminal_state'])
            if (x['grid_index'],x['seed'],x['tGamma'],x['n_steps'])!=(g,.99,.01,steps) or (
                  y.shape!=(2*n,) or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all()):
                raise ArithmeticError('Terminal state, fixed seed, and clock must all match')
            born=float(np.dot(k.phi_volume,y[:n]))
            c=float(np.dot(k.chi_volume,y[n:]-daughter_seed(k,.99)))
            tol=abs(born-c)/max(born,1e-100)
            if abs(born/x['n_generated']-1)>2e-14 or max(tol,x['relative_energy_reclosure'])>2e-8:
                raise ArithmeticError('Original paired finite energy and number tests failed')
            ladder.append(dict(steps=steps,generated=born,cold_fraction=float(np.dot(k.phi_volume*y[:n],cold)/born),mean_q=x['scalar_mean_q'],
                              gross_energy_limited=x['integrated_gross_energy_removed_fraction'],
                              gross_energy_reclosure=x['relative_energy_reclosure'],
                              raw_sha256=sha256(v).hexdigest()))
        result.append(dict(grid=g,untouched_stock_case_name=case_name.removesuffix('.gz'),stock_sha256=stock_hash,
                            old_n_generated=before['n_generated'],old_cold_fraction=before['n_below_q_0p1']/before['n_generated'],
                            old_mean_q=before['mean_q'],new_ladder=ladder,
                            relative_time_step_number_change=abs(ladder[0]['generated']/ladder[1]['generated']-1),
                            new_over_old_generated=ladder[1]['generated']/before['n_generated']))
    old=[a['old_n_generated'] for a in result]
    new=[a['new_ladder'][-1]['generated'] for a in result]
    return dict(scope='Same fixed-bath initial seed and geometry. Finite age only, no converged or saturated spectrum.',
                original_source_sha256=STOCK,time=.01,seed=.99,
                old_max_over_min=max(old)/min(old),new_max_over_min=max(new)/min(new),by_grid=result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('stock_path',type=Path);p.add_argument('--packed',action='store_true')
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
