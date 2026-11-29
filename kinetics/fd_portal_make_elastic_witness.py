"""Make the normalized reciprocal witness from a 64-panel frozen receipt."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import numpy as np


def build(path):
    b=path.read_bytes()
    a=json.loads(b)
    v=a['tests']['[0, 1, 2]']
    n=len(a['edges'])-1
    table=np.asarray(v['symmetric_relative_rate_witness'])
    M=np.asarray(a['per_bin_signed'])
    if table.shape!=(3*n*n,) or M.shape!=(3*n*n,5) or np.any(abs(table)>1.):
        raise ValueError("Incompatible normalized tape")
    pred=.01*(table@M[:,3])
    base=a['reference_values'][3]
    if abs(pred/base-v['units_per_one_percent_rate_box'])>2e-15:
        raise ArithmeticError("Warm receipt and witness disagree")
    if np.max(np.abs((table@M[:,:3])/np.max(np.abs(M[:,:3]),axis=0)))>1e-8:
        raise ArithmeticError("Witness does not preserve the three claimed moments")
    return dict(scope='64-panel Simpson weights match the frozen quadrature of the 32 equal SSPRK steps',
        panels=64,edges=a['edges'],source_sha256=sha256(b).hexdigest(),
        constraints=['local heat','endpoint kinetic','endpoint pressure'],baseline_warm=base,
        fraction_per_one_percent=v['units_per_one_percent_rate_box'],witness=table.tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source',type=Path)
    print(json.dumps(build(p.parse_args().source),indent=2,allow_nan=False))
