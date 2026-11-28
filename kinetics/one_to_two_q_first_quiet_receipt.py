"""Compare no-stimulation with the same-geometry archived conservative branch."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_entropy_event_trial import model

Q='f76752758c1d66a9354657d6c8d37b3196655235a1d2e586d86b836ae7568d82'
L='20e6b972dedeb4f20ad33043465a167cb62b8164fe3bf4ff5947f6fcde250fa9'


def read(p,h=None):
    b=p.read_bytes()
    if p.suffix=='.gz':b=gzip.decompress(b)
    d=sha256(b).hexdigest()
    if h is not None and d!=h:raise ArithmeticError('Exact published control required')
    return json.loads(b),d


def run(root,qfirst,late,geometry):
    q,_=read(qfirst,Q); l,_=read(late,L)
    x=q['comparisons'][1];n=180;k=model(2)
    geo,_=read(geometry,x['source_geometry_sha256'])
    a=x['clocks'][-1];b=l['results'][0]['records'][-1]
    strong={.01:(a['generated'],a['cold_shell_mean_fraction']),
            .02:(b['n_generated'],b['cold_mean_shell_fraction'])}
    out=[]
    for step in (4000,8000):
        p=root/f'qE2-quiet-{step}.json'
        if not p.is_file(): p=p.with_suffix('.json.gz')
        r,h=read(p)
        y=np.asarray(r['terminal_state'])
        if ((r['receiving_shells'],r['seed'],r['steps'])!=(n,.99,step) or r['matched_geometry']!=geo
             or y.shape!=(2*n,) or min(y)<0 or max(y[n:])>1 or not np.isfinite(y).all()
             or [v['tGamma'] for v in r['observed']]!=[.01,.02]
             or abs(float(np.dot(y[:n],k.phi_volume))/r['observed'][-1]['generated']-1)>2e-14):
            raise ArithmeticError('Wrong matched geometry or invalid trajectory')
        pairs=[]
        for v in r['observed']:
            if min(v['generated'],v['cold_absolute'])<=0 or v['energy_reclosure']>2e-8:
                raise ArithmeticError('No-stimulation moment gate failed')
            s,c=strong[v['tGamma']]
            pairs.append(dict(tGamma=v['tGamma'],quiet_number=v['generated'],quiet_cold_share=v['cold_fraction'],
                              full_to_quiet_number=s/v['generated'],full_to_quiet_cold_number=s*c/v['cold_absolute']))
        out.append(dict(steps=step,sha256=h,values=pairs))
    return dict(scope='Same finite numerical route but no Bose stimulation, retaining inverse and Pauli. Comparison is diagnostic, not distinct physics.',
                exact_q_first_sha256=Q,exact_later_sha256=L,clock_comparison=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','qfirst','late','geometry'):p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
