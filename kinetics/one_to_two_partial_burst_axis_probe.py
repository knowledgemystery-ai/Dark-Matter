"""Hold all but one discretization knob fixed for the near-equilibrated daughter seed."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_partial_burst_control import STOCK, solve, stock

BASE=(180,240,120)
ARMS={'daughter_coarse':(100,240,120),'mother_coarse':(180,140,120),'angle_coarse':(180,240,72),
      'daughter_fine':(240,240,120),'mother_fine':(180,300,120),'angle_fine':(180,240,192)}
XI=.99


def run(flag):
    if sha256(Path(stock.__file__).read_bytes()).hexdigest()!=STOCK:
        raise ArithmeticError('Must hold the documented original operator fixed')
    cfg=ARMS[flag]
    axes=[i for i,(a,b) in enumerate(zip(cfg,BASE,strict=True)) if a!=b]
    if len(axes)!=1: raise ArithmeticError('Single-axis numerical comparisons only')
    k=stock.FlatThermalDecay(*cfg)
    eq,en=k.detailed_balance_error()
    if not eq<1e-10 or not en<1e-12: raise ArithmeticError('Exact event identities failed')
    r=solve(k,XI,True)
    source=k.rateprefactor*k.parent_fermi
    return dict(scope='Only one original numerical resolution changed; all physical and quantum assumptions fixed.',
                name=flag,base_grid=list(BASE),changed_axis=axes[0],grid=list(cfg),source_sha256=STOCK,
                q_edges=k.edges.tolist(),event_geometry=dict(min_direct_scalar_q=float(k.qphi.min()),
                    count_q_lt_0p01=int(np.sum(k.qphi<.01)),
                    spontaneous_gross_rate_q_lt_0p01=float(np.sum(source[k.qphi<.01]))),
                trace=r)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('arm',choices=tuple(ARMS))
    print(json.dumps(run(p.parse_args().arm),indent=2,allow_nan=False))
