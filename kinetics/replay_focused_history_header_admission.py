"""Pinned-function replay, synthetic CLASS-format tables; no native solver run."""
import ast
import hashlib
import json
import re
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

LABELS = {'joined_on_l36': 'on', 'joined_off_l36': 'off'}
KEYS = ['tau', 'a', 'delta_cdm', 'delta_ncdm[0]', 'cs2_ncdm[0]']
ADVERSE = [
    'duplicate_delta', 'duplicate_cs2', 'duplicate_ordinal', 'zero_ordinal',
    'out_of_order', 'gap_unused', 'leading_zero', 'negative_first',
    'malformed_prefix', 'suffix_delta', 'wrong_tau_unit', 'duplicate_tau_alias',
    'missing_delta', 'missing_cs2', 'empty_label', 'duplicate_unused',
    'colon_unused', 'two_headers', 'conflicting_headers', 'other_numbered_header',
    'no_header', 'extra_unlabelled', 'missing_unused_column', 'ragged_unused',
    'nonnumeric_unused',
]
VALID = ['bare', 'native_unit', 'native_spacing', 'extra_numeric', 'reordered',
         'extra_nonfinite', 'extra_comment', 'unused_space_label']
RECOVERED = ['decoy_comment']


def load(focused, helper):
    ns = globals().copy()
    fingerprints = {}
    for path, names in [(helper, {'fields', 'indices'}),
                        (focused, {'match', 'history', 'read_history_columns'})]:
        source = Path(path).read_text()
        for node in ast.parse(source).body:
            if isinstance(node, ast.FunctionDef) and node.name in names:
                excerpt = ast.get_source_segment(source, node)
                fingerprints[node.name] = hashlib.sha256(excerpt.encode()).hexdigest()
                exec(compile(excerpt, str(path), 'exec'), ns)
    return ns['history'], fingerprints


def fixture(directory, case):
    ks = [2.6944, 6.736]
    (directory/'on.log').write_text(''.join(
        f'Mode k={k}: switch on ncdm fluid approximation at tau=10\n' for k in ks))
    for name in ('on', 'off'):
        (directory/f'{name}.ini').write_text(
            f'root = {name}\nncdm_fluid_approximation = {2 if name == "on" else 3}\nl_max_ncdm = 36\n')
        for i, k in enumerate(ks):
            t = np.geomspace(1, 1000, 81)
            a = np.geomspace(.001, .1, 81)
            c = -1.-np.log(t)/10
            d = .8*c
            cs = np.full_like(t, .02)
            X = np.column_stack((t, a, c, d, cs))
            labels = KEYS.copy()
            prefix = '# '
            extras = []
            numbers = None
            ragged = False
            nonnumeric = False
            if case in ('native_unit', 'native_spacing'):
                labels[0] = 'tau [Mpc]'
            if case in ('extra_numeric', 'extra_nonfinite', 'unused_space_label'):
                labels += ['unused label' if case == 'unused_space_label' else 'phi']
                X = np.column_stack((X, np.full_like(t, np.nan if case == 'extra_nonfinite' else 3.)))
            if case == 'reordered':
                order = [2, 0, 4, 1, 3]
                labels = [labels[j] for j in order]
                X = X[:, order]
            if case == 'extra_comment':
                extras = ['# unrelated metadata']
            if case == 'decoy_comment':
                extras = ['# description mentions delta_ncdm[0] but is not the numbered header']
            if i == 0 and name == 'off':
                if case == 'duplicate_delta':
                    labels += ['delta_ncdm[0]']
                    X = np.column_stack((X, d*np.where(t > 30, 1.25, 1.)))
                if case == 'duplicate_cs2':
                    labels += ['cs2_ncdm[0]']
                    X = np.column_stack((X, 2*cs))
                if case == 'duplicate_ordinal': numbers = [1, 2, 3, 4, 4]
                if case == 'zero_ordinal': numbers = [1, 2, 3, 4, 0]
                if case == 'out_of_order':
                    labels[0], labels[1] = labels[1], labels[0]
                    numbers = [2, 1, 3, 4, 5]
                if case == 'gap_unused':
                    labels += ['phi']; X = np.column_stack((X, cs)); numbers = [1, 2, 3, 4, 5, 7]
                if case == 'leading_zero': numbers = ['01', 2, 3, 4, 5]
                if case == 'negative_first': numbers = [-1, 2, 3, 4, 5]
                if case == 'malformed_prefix': prefix = '# junk '
                if case == 'suffix_delta': labels[3] += ' shadow'
                if case == 'wrong_tau_unit': labels[0] = 'tau [s]'
                if case == 'duplicate_tau_alias':
                    labels[0] = 'tau [Mpc]'; labels += ['tau']; X = np.column_stack((X, t))
                if case == 'missing_delta': labels[3] = 'delta_ncdm[1]'
                if case == 'missing_cs2': labels[4] = 'cs2_ncdm[1]'
                if case == 'empty_label': labels[1] = ''
                if case in ('duplicate_unused', 'colon_unused'):
                    labels += ['phi', 'phi' if case == 'duplicate_unused' else 'phi:bad']
                    X = np.column_stack((X, cs, cs))
                if case == 'other_numbered_header': extras = ['# 1:unrelated']
                if case == 'missing_unused_column': labels += ['phi']
                if case == 'extra_unlabelled': X = np.column_stack((X, cs))
                if case in ('ragged_unused', 'nonnumeric_unused'):
                    labels += ['phi']; X = np.column_stack((X, cs))
                    ragged = case == 'ragged_unused'; nonnumeric = case == 'nonnumeric_unused'
            if numbers is None: numbers = list(range(1, len(labels)+1))
            sep = '     ' if case == 'native_spacing' else ' '
            header = prefix + sep.join(f'{n}:{label}' for n, label in zip(numbers, labels))
            with (directory/f'{name}_00_perturbations_k{i}_s.dat').open('w') as out:
                out.write(f'#scalar perturbations for mode k = {k} Mpc^(-1)\n')
                for line in extras: out.write(line+'\n')
                if not (i == 0 and name == 'off' and case == 'no_header'):
                    out.write(header+'\n')
                if i == 0 and name == 'off' and case in ('two_headers', 'conflicting_headers'):
                    out.write(header.replace('4:delta_ncdm[0] 5:cs2_ncdm[0]',
                        '4:cs2_ncdm[0] 5:delta_ncdm[0]')+'\n' if case == 'conflicting_headers' else header+'\n')
                for j, row in enumerate(X):
                    values = [f'{v:.17g}' for v in row]
                    if j == 20 and ragged: values.pop()
                    if j == 20 and nonnumeric: values[-1] = 'bad'
                    out.write(' '.join(values)+'\n')


def run(fn, case):
    with tempfile.TemporaryDirectory() as td:
        directory = Path(td)
        fixture(directory, case)
        try:
            result = fn(directory)
            json.dumps(result, allow_nan=False)
            return {'outcome': 'finite', 'result': result}
        except Exception as e:
            return {'outcome': type(e).__name__, 'message': str(e).replace(td, '<fixture>')}


def main():
    old, old_fp = load(sys.argv[1], sys.argv[2])
    new, new_fp = load(sys.argv[3], sys.argv[2])
    baseline = run(old, 'bare')
    rows = []
    for case in ADVERSE+VALID+RECOVERED:
        a, b = run(old, case), run(new, case)
        rows.append({'case': case, 'expected': 'reject' if case in ADVERSE else 'valid',
                     'old': a, 'new': b,
                     'exact': a.get('result') is not None and a['result'] == b.get('result'),
                     'new_exact_baseline': b.get('result') is not None and b['result'] == baseline.get('result')})
    summary = {'optimized': not __debug__, 'adverse': len(ADVERSE),
               'old_finite': sum(r['old']['outcome'] == 'finite' for r in rows if r['case'] in ADVERSE),
               'candidate_valueerror': sum(r['new']['outcome'] == 'ValueError' for r in rows if r['case'] in ADVERSE),
               'valid': len(VALID), 'valid_exact': sum(r['exact'] for r in rows if r['case'] in VALID),
               'recovered': sum(r['new_exact_baseline'] and r['old']['outcome'] != 'finite' for r in rows if r['case'] in RECOVERED)}
    print(json.dumps({'summary': summary, 'source_sha256': {'old': old_fp, 'new': new_fp}, 'rows': rows},
                     allow_nan=False, indent=2))
    if not (summary['candidate_valueerror'] == len(ADVERSE) and summary['valid_exact'] == len(VALID)
            and summary['recovered'] == len(RECOVERED)):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
