"""Compare guaranteed shared finite margins at four independently prescribed caps."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from fd_portal_entropy_joint_matrix_margin import DATE,EXCESS_AREA,MATRIX_SHA,solve,val

CAPS=(F('11.21'),F(12),F(14),F(16))
MIN_SHA='1408afa26e81f878732a027533910788719b852a4a3d713e17409fc36fb73bca'


def run(root):
    p=(root/f'fd-portal-entropy-minimum-slew-matrices-{DATE}.json').read_bytes()
    q=(root/f'fd-portal-entropy-minimum-slew-budget-{DATE}.json').read_bytes()
    if sha256(p).hexdigest()!=MATRIX_SHA or sha256(q).hexdigest()!=MIN_SHA:
        raise ArithmeticError('Require exact archived held matrices and the independently accepted minimum budget')
    a=json.loads(p)
    b=json.loads(q)
    X=a['rows']
    width=X[0]['exact_binary_widths']
    if any(x['exact_binary_widths']!=width for x in X):
        raise ArithmeticError('Differences across numerical views cannot change the clock')
    H=[x['normalized_reference_form'] for x in X]
    R=[x['normalized_interval_excess_forms'] for x in X]
    budget=min(val(x['unrestricted_area_interval'][1])*EXCESS_AREA for x in X)
    anchor=b['rows'][1]['strict_feasible_suppression']
    cases=[solve(H,R,width,budget,anchor,V) for V in CAPS]
    c=[x['shared_margin_interval'] for x in cases]
    if not all(x[1]<y[0] for x,y in zip(c[:-1],c[1:],strict=True)):
        raise ArithmeticError('Both exact enclosures must distinguish every selected neighboring cap')
    return dict(normalized_adjacent_variation_caps=list(map(float,CAPS)),shared_cases=cases,
                minimum_reference_sha256=MIN_SHA,matrix_archive_sha256=MATRIX_SHA,
                scope='Four exact-input finite held contraction margin tests; no arbitrary waveform, physical control, or continuum-error claim.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('root',type=Path)
    print(json.dumps(run(p.parse_args().root),indent=2,allow_nan=False))
