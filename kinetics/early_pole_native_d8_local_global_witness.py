"""Certify fixed constants that preserve whole signs but reverse admitted subband signs."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

FULL = '8a12a00603c8d68e2213d27d20e6aa5ba0e39f6e40aeeb431d41210949131708'
LOCAL = 'f91753662840efb08214aff85fccb2662f1b2be07915580ccaf43eb4fdcd093f'


def check_signature(p, rows):
    flips, uncertain = [], []
    for r in rows:
        l, h = map(F, r['neutrality_exact'])
        if not 0 < l <= h or r['held_sign'] not in (-1, 1):
            raise ArithmeticError('Invalid prior strict sign or neutral enclosure')
        k = 1 if p > h else -1 if p < l else 0
        if k == 0:
            uncertain.append(r)
        elif k != r['held_sign']:
            flips.append({k: r[k] for k in ('level', 'q', 'moment', 'held_sign', 'neutrality_exact')})
    return flips, uncertain


def run(whole, subbands):
    raw = [p.read_bytes() for p in (whole, subbands)]
    if [sha256(x).hexdigest() for x in raw] != [FULL, LOCAL]:
        raise ArithmeticError('Use the two exact independently replayed receipts')
    a, b = map(json.loads, raw)
    if b['exact_whole_reference_sha256'] != FULL or a['nominal_occupation'] != b['nominal_occupation']:
        raise ArithmeticError('Need common chart support at the original n')
    n = F(a['nominal_occupation'])
    w, = [u for u in a['constant_windows'] if u['moment_count_up_to'] == 3]
    lo, hi = map(F, w['constant_open_occupation_exact'])
    rows = [v for c in b['chart_band_boxes'] for v in c['observations']]
    n_whole = sum(len(c['observed_moments']) for c in a['charts'])
    if len(rows) != 35 or n_whole != 7:
        raise ArithmeticError('All 35 admitted row constraints are required')
    out = []
    for f in (F(93,100), F(26,25)):
        p = n*f
        v, ambiguous = check_signature(p, rows)
        if not lo < p < hi or ambiguous or not v:
            raise ArithmeticError('Must show definite local reversals within the whole strict corridor')
        out.append(dict(occupation_factor=str(f), occupation=float(p), occupation_exact=str(p),
                        reversed_subband_rows=v, reversed_subband_row_count=len(v),
                        unchanged_subband_row_count=len(rows)-len(v), unchanged_whole_row_count=n_whole))
    return dict(scope='Whole stable and local unstable at two fixed constant points; finite observed kernel only.',
                exact_whole_receipt_sha256=FULL, exact_subband_receipt_sha256=LOCAL, witnesses=out)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('whole', type=Path)
    parser.add_argument('subbands', type=Path)
    print(json.dumps(run(**vars(parser.parse_args())), indent=2, allow_nan=False))
