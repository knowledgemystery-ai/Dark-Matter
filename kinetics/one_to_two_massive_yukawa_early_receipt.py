"""Validate the adjacent sampled shared-clock crossover on each receiving chart."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_massive_yukawa_early_cross import END,SAMPLES


def run(p):
    out={}
    expected=np.arange(1,SAMPLES+1)*END/SAMPLES
    for grid in 180,240:
        cases=[];first=[]
        for steps in 800,1600:
            f=p/f'one-to-two-massive-yukawa-early-cross-g{grid}-n{steps}-2026-11-29.json.gz'
            b=gzip.decompress(f.read_bytes());a=json.loads(b);r=a['records']
            if (a['receiving_shells']!=grid or a['steps']!=steps
                or abs(a['physical_reference_width_ratio']-.6859)>2e-15
                or len(r)!=SAMPLES or not np.allclose([z['clock'] for z in r],expected,rtol=0,atol=5e-19)):
                raise ArithmeticError('Exact sampled time and receiving chart required')
            m=a['initial_rates'][1]/a['initial_rates'][0]
            if not .79<m<.82:
                raise ArithmeticError('Separate initial slope witness')
            for z in r:
                u,v=z['counts']
                if not (min(u,v)>0 and abs(v/u-z['ratio'])<1e-12
                        and z['gross_count_or_energy_residual']<2e-8):
                    raise ArithmeticError('Raw paired counts and independent energy ledger')
            i=next(i for i,z in enumerate(r) if z['ratio']>1)
            if i<=0 or r[i-1:i+1]!=a['first_sampled_crossing_bracket']:
                raise ArithmeticError('Check all earlier stored sampling times')
            u,v=r[i-1],r[i]
            first.append(i)
            cases.append(dict(steps=steps,raw_uncompressed_sha256=sha256(b).hexdigest(),
                        earlier=u,later=v,initial_shared_clock_slope_ratio=m,
                        last=r[-1]))
        if first[0]!=first[1]:
            raise ArithmeticError('Each chart must preserve bracket under time halving')
        out[str(grid)]=cases
    u=out['180'][-1];v=out['240'][-1]
    bracket=[min(u['earlier']['clock'],v['earlier']['clock']),
             max(u['later']['clock'],v['later']['clock'])]
    return dict(scope='First sampled crossover per held-receiver chart, not a physical onset.',
                two_chart_sampled_envelope=bracket,rows=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('p',type=Path)
    a=p.parse_args();print(json.dumps(run(a.p),indent=2,allow_nan=False))
