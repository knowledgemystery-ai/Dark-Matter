"""Recover independently normalized paired B,D boxes on the original D2/D4 low cut."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from early_pole_native_cold_lowest_exact_aperture import contract, merge, read, Q, TOL
from early_pole_native_cold_lowest_signed_moments import run as accepted_signs

SIGNED = '987ae6727957c1acd5e595ef1b9d24f74885d82246b6c305a1b9de631bf96104'


def run(root, patches, number_receipt, signed_receipt):
    raw = signed_receipt.read_bytes()
    if sha256(raw).hexdigest() != SIGNED:
        raise ArithmeticError('Use the exact signed lower two-chart receipt')
    ref = json.loads(raw)
    if ref != accepted_signs(root, patches, number_receipt):
        raise ArithmeticError('Must replay the original and signed lower receipts')
    n = F(ref['held_n'])
    charts = []
    with TemporaryDirectory() as d:
        for v in ref['charts']:
            k = v['level']
            a = []
            for m in (1, 2):
                p, old, _, g, n0 = contract(root, patches, k, m)
                if F(n0) != n:
                    raise ArithmeticError('Changed held occupation')
                out = Path(d)/f'd{k}m{m}.jsonl'
                merge(old, p, g, out)
                q = [r for r in read(out) if Q[0] <= r['bounds'][0] < r['bounds'][1] <= Q[1]]
                if len(q) != v['panel_count']:
                    raise ArithmeticError('Changed panel count')
                a.append(q)
            rows = []
            for j, ref_row in enumerate(v['observed']):
                b, ds = [], []
                for u, w in zip(*a, strict=True):
                    if u['bounds'] != w['bounds']:
                        raise ArithmeticError('Changed lower panel identity')
                    z, y = u['coeff'][j], w['coeff'][j]
                    if any(t <= 0 or t0 <= 0 or abs(t/t0-1.) > TOL
                           for t, t0 in zip(z, y, strict=True)):
                        raise ArithmeticError('Wrong original coefficient gate')
                    b.append(sorted(map(F, (z[1], y[1]))))
                    ds.append(sorted(map(F, (z[2],y[2]))))
                B, D = [tuple(map(sum, zip(*t, strict=True))) for t in (b, ds)]
                if [str(n*D[0]-B[1]), str(n*D[1]-B[0])]!=ref_row['exact_accumulated_inputs']:
                    raise ArithmeticError('Reconstructed low boxes do not close their exact net')
                rows.append(dict(moment=j,inverse_exact=list(map(str,B)),slope_exact=list(map(str,D)),
                                 neutrality_exact=[str(B[0]/D[1]),str(B[1]/D[0])]))
            charts.append(dict(level=k,bands=rows,panel_count=v['panel_count']))
    return dict(scope='Matched lower D2 number and lower D4 three moments only.',
                q=Q,same_held_occupation=float(n),charts=charts,signed_receipt_sha256=SIGNED)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','patches','number_receipt','signed_receipt'):
        p.add_argument(k,type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
