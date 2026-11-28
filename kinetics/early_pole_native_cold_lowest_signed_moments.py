"""Exact signed boxes from the already completed matched low D2/D4 source."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np

from early_pole_native_cold_lowest_exact_aperture import (
    Q, TOL, contract, finish, merge, positive_affine, read,
)
from early_pole_native_d8_complete_upper_union import sum_ranges

SOURCE = 'c05b709f3cf0ef674eab92773a3e605cb8a730914c27feb80949b720306a7e21'


def run(root, patches, number_receipt):
    old_raw = number_receipt.read_bytes()
    if sha256(old_raw).hexdigest() != SOURCE:
        raise ArithmeticError('Use the exact previously admitted number receipt')
    old = json.loads(old_raw)
    if old != finish(root, patches) or old['q'] != Q:
        raise ArithmeticError('Failed to reclose the exact original number receipt')
    n = F(old['held_occupation'])
    result = []
    with TemporaryDirectory() as work:
        for k, n_mom, c in zip((2, 4), (1, 3), old['charts'], strict=True):
            if c['level'] != k or c['maximum_relative_paired_difference'] > TOL:
                raise ArithmeticError('Wrong original matched scope')
            nodes, edges = [], []
            for m in (1, 2):
                p, b, _, g, held = contract(root, patches, k, m)
                if F(held) != n:
                    raise ArithmeticError('Changed held occupation')
                out = Path(work) / f'd{k}-m{m}.jsonl'
                merge(b, p, g, out)
                kept = [r for r in read(out) if Q[0] <= r['bounds'][0] < r['bounds'][1] <= Q[1]]
                supports = [r['bounds'] for r in kept]
                if (not supports or [supports[0][0], supports[-1][1]] != Q or
                    any(a[1] != b[0] for a, b in zip(supports[:-1], supports[1:], strict=True))):
                    raise ArithmeticError('Missing or overlapping aperture panels')
                if len(kept) != c['rows'][m-1]['selected_panels']:
                    raise ArithmeticError('Changed panel count')
                edges.append(supports)
                for r in kept:
                    positive_affine(np.asarray(r['coeff']), g['scalar_mass'])
                nodes.append([r['coeff'] for r in kept])
            if edges[0] != edges[1]:
                raise ArithmeticError('Different exact panel partitions')
            rows = []
            for j in range(n_mom):
                parts = []
                for v, w in zip(*nodes, strict=True):
                    B = sorted((F(v[j][1]), F(w[j][1])))
                    D = sorted((F(v[j][2]), F(w[j][2])))
                    parts.append((n*D[0]-B[1], n*D[1]-B[0]))
                rows.append(sum_ranges(*parts))
            if not all(isclose(float(F(a)), b, rel_tol=1e-12, abs_tol=0)
                       for a, b in zip(rows[0]['exact_accumulated_inputs'], c['net_box'], strict=True)):
                raise ArithmeticError('Exact rational number sign must reclose the original reduction')
            result.append(dict(level=k, moment_count=n_mom, panel_count=len(edges[0]), observed=rows))
    return dict(scope='Exact q=[1,3]e-6 using only the original paired D2 and D4 finite weighted inputs. D2 number only.',
                q=Q, held_n=float(n), charts=result, exact_number_receipt_sha256=SOURCE)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for k in ('root', 'patches', 'number_receipt'):
        p.add_argument(k, type=Path)
    print(json.dumps(run(**vars(p.parse_args())), indent=2, allow_nan=False))
