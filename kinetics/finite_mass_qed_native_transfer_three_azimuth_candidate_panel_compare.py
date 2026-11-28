"""Compare only explicitly complete original stock rows to candidate rows."""
import argparse
import json
from pathlib import Path

import numpy as np

from finite_mass_qed_native_transfer_axis_probe import setup

TOL=3e-5


def run(root,stock,candidates,indices):
    x,_,_=setup(root,2)
    m,w=x['mass'],x['omega']
    # Readers must not treat an in-progress last line as a numerical panel.
    raw=stock.read_bytes().splitlines(keepends=True)
    complete=[json.loads(s) for s in raw if s.endswith(b'\n')]
    ids=[r['panel'] for r in complete]
    if ids!=list(range(len(complete))):
        raise ArithmeticError('Original stock rows must be independently complete and ordered')
    out=[]
    for i in indices:
        if i not in ids:
            raise ArithmeticError('No comparison to missing stock records')
        a=complete[i]
        b=json.loads((candidates/f'candidate-2-{i:03d}.json').read_bytes())
        if (a['grid']!='fine' or a['band']!='transfer_bridge' or a['omega']!=w or a['mesh']!=[6,12,12,24]
            or b['outer_rule']!=[6,12,12] or b['effective_azimuth']!=34 or b['panel']!=i
            or a['limits']!=b['limits'] or b['candidate']!='quadratic-three-node'):
            raise ArithmeticError('Different frozen stock and candidate scope')
        u,v=[np.asarray(z['number_scalar_energy_and_centered_coefficients']) for z in (a,b)]
        err=lambda c,d:float(np.max(abs(c-d)/np.maximum(np.maximum(abs(c),abs(d)),1e-65)))
        k=err(u,v)
        h=err((w-m)*u[0]-u[2],(w-m)*v[0]-v[2])
        out.append(dict(panel=i,q=a['limits'],max_moment_difference=k,max_charged_difference=h,
                        passes_local_unchanged_tolerance=max(k,h)<=TOL))
    return dict(comparisons=out,scope='Only explicitly completed stock/candidate panels; changes both evaluator and azimuth order (24 to 34), no inference on whole bridge.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','stock','candidates'):
        p.add_argument(k,type=Path)
    p.add_argument('indices',type=int,nargs='+')
    a=p.parse_args()
    print(json.dumps(run(**vars(a)),indent=2,allow_nan=False))
