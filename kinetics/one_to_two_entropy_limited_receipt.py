"""Exact trace custody and independent paired summary for the finite limiter test."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model
from one_to_two_partial_burst_control import daughter_seed


def run(root):
    groups=[]
    for g in (0,1,2):
        k=model(g)
        for s in ('0','.99'):
            z=[]
            for a in (400,800):
                name=f'g{g}-s{s}-n{a}.json'
                p=root/name
                packed=root/(name+'.gz')
                raw=p.read_bytes() if p.is_file() else gzip.decompress(packed.read_bytes())
                u=json.loads(raw)
                y=np.asarray(u['terminal_state'])
                n=k.nq
                seed=float(s)
                if (u['grid_index']!=g or u["seed"]!=seed or u['n_steps']!=a or u['tGamma']!=.001
                    or y.shape!=(2*n,) or not np.isfinite(y).all() or min(y)<0 or max(y[n:])>1):
                    raise ArithmeticError('An exact complete physical accepted trace is required')
                born=np.dot(k.phi_volume,y[:n])
                inc=np.dot(k.chi_volume,y[n:]-daughter_seed(k,seed))
                counts=abs(born-inc)/max(born,1e-100)
                if abs(born/u['n_generated']-1)>2e-14 or max(counts,u['relative_energy_reclosure'])>2e-8:
                    raise ArithmeticError('Stored count or energy ledger failed independent check')
                z.append(dict(step_count=a,generated=float(born),mean_q=u['scalar_mean_q'],
                              cold=u['cold_fraction'],gross_energy_limited=u['integrated_gross_energy_removed_fraction'],
                              gross_energy_reclosure=u['relative_energy_reclosure'],
                              raw_sha256=sha256(raw).hexdigest()))
            r=abs(z[0]['generated']/z[1]['generated']-1)
            groups.append(dict(grid=g,seed=float(s),reported_time_ladder=z,relative_time_step_number_change=float(r)))
    return dict(scope='Finite tGamma=.001 controlled alternatives; qualitative early ignition, no saturated yield or spatial limit.',groups=groups)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
