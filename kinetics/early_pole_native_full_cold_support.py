"""Exact addition of adjacent observed held boxes on the native cold charts."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path
import re

from early_pole_native_d8_complete_upper_union import sum_ranges

LOW24 = '987ae6727957c1acd5e595ef1b9d24f74885d82246b6c305a1b9de631bf96104'
UPPER = '5716987fcea786b92fcbb72b434a482603b9c1212fafa9d30cf911fa7a2dfaeb'
LOW_Q = [1e-6, 3e-6]
UP_Q = [3e-6, 1.5e-5]
PANELS = list(range(36))
GATE = 6e-5


def join(low, d8, upper):
    n = upper['common_held_n']
    if (low['q'] != LOW_Q or d8['q'] != LOW_Q or upper['exact_joined_q'] != UP_Q
            or low['held_n'] != n or d8['held_n'] != n or not isfinite(n) or n <= 0):
        raise ArithmeticError('Exact adjacent q domains at the identical held occupation required')
    if (d8['strict_gate'] != GATE or d8['exact_ids'] != PANELS
            or len(d8['weighted_and_raw_max_drift']) != 2
            or not all(0 <= x <= GATE for x in d8['weighted_and_raw_max_drift'])):
        raise ArithmeticError('Original lower D8 two-mesh tolerance and support required')
    for k, mesh in enumerate(d8['node_hashes'], 1):
        names = {f'upper-{j:03d}-{i:02d}.json' for j in PANELS for i in range(2**(k+1))}
        if set(mesh) != names or not all(re.fullmatch(r'[0-9a-f]{64}', x) for x in mesh.values()):
            raise ArithmeticError('Exact lower D8 node identity set required')
    if len(d8['node_hashes']) != 2:
        raise ArithmeticError('Both original lower D8 meshes are required')
    a, b = low['charts']
    c = dict(level=8, moment_count=3,
             observed=[dict(exact_accumulated_inputs=r['exact']) for r in d8['net_weighted']])
    total = []
    for k, nv, lo, hi in zip((2, 4, 8), (1, 3, 3), (a, b, c), upper['by_level'], strict=True):
        if (lo['level'] != k or hi['level'] != k or lo['moment_count'] != nv
                or hi['moment_count'] != nv or len(lo['observed']) != nv or len(hi['joined']) != nv):
            raise ArithmeticError('D2 must remain number-only; require all admitted D4/D8 moments')
        rows = []
        for u, v in zip(lo['observed'], hi['joined'], strict=True):
            x, y = (r['exact_accumulated_inputs'] for r in (u, v))
            q = sum_ranges(x, y)
            q['support_parts_exact'] = [list(map(str, map(F, p))) for p in (x, y)]
            rows.append(q)
        total.append(dict(level=k, moment_count=nv, observed=rows))
    return dict(scope='Joined observed finite held boxes only. D2 number only. No continuum error, physical distribution or CLASS constraint.',
                held_n=n, q=[LOW_Q[0], UP_Q[-1]], exact_shared_cut=LOW_Q[-1], by_level=total)


def run(low24, low8, upper, low8_sha):
    raw = [f.read_bytes() for f in (low24, low8, upper)]
    hashes = [sha256(r).hexdigest() for r in raw]
    if hashes != [LOW24, low8_sha, UPPER]:
        raise ArithmeticError('Require the three exact already accepted numerical receipts')
    return dict(**join(*map(json.loads, raw)), input_sha256=hashes)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for key in ('low24', 'low8', 'upper'):
        p.add_argument(key, type=Path)
    p.add_argument('low8_sha', help='Independent and frozen SHA-256 of the accepted [1,3] D8 receipt')
    print(json.dumps(run(**vars(p.parse_args())), indent=2, allow_nan=False))
