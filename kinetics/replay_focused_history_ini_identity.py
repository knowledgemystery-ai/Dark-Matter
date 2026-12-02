"""Pinned AST replay of focused history INI identity; synthetic CLASS-format tables."""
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
ADVERSE = {
    'reversed_fluid': ('3', '2', '36', '36', None),
    'on_disabled_other': ('1', '3', '36', '36', None),
    'off_active_other': ('2', '1', '36', '36', None),
    'on_invalid': ('nan', '3', '36', '36', None),
    'off_invalid': ('2', 'nan', '36', '36', None),
    'on_multi': ('2,3', '3', '36', '36', None),
    'off_multi': ('2', '2,3', '36', '36', None),
    'on_empty': ('', '3', '36', '36', None),
    'off_empty': ('2', '', '36', '36', None),
    'on_noncanonical': ('02', '3', '36', '36', None),
    'off_noncanonical': ('2', '3.0', '36', '36', None),
    'lmax_50': ('2', '3', '50', '50', None),
    'lmax_0': ('2', '3', '0', '0', None),
    'lmax_missing': ('2', '3', None, None, None),
    'lmax_empty': ('2', '3', '', '', None),
    'lmax_multi': ('2', '3', '36,50', '36,50', None),
    'lmax_noncanonical': ('2', '3', '36.0', '36.0', None),
    'evolver_rk': ('2', '3', '36', '36', '0'),
    'evolver_unknown': ('2', '3', '36', '36', '2'),
    'evolver_empty': ('2', '3', '36', '36', ''),
    'evolver_multi': ('2', '3', '36', '36', '0,1'),
    'evolver_noncanonical': ('2', '3', '36', '36', '1.0'),
}
VALID = {'implicit_default': ('2', '3', '36', '36', None),
         'explicit_default': ('2', '3', '36', '36', '1'),
         'native_unit': ('2', '3', '36', '36', None),
         'post_switch_delta': ('2', '3', '36', '36', None),
         'exact_duplicate_row': ('2', '3', '36', '36', None)}


def load(focused, helper=None):
    ns = globals().copy()
    fingerprints = {}
    sources = [(focused, {'fields', 'match', 'read_history_columns', 'history'})] if helper is None else [
        (helper, {'fields'}), (focused, {'match', 'read_history_columns', 'history'})]
    for path, names in sources:
        source = Path(path).read_text()
        for node in ast.parse(source).body:
            if isinstance(node, ast.FunctionDef) and node.name in names:
                excerpt = ast.get_source_segment(source, node)
                fingerprints[node.name] = hashlib.sha256(excerpt.encode()).hexdigest()
                exec(compile(excerpt, str(path), 'exec'), ns)
    if set(fingerprints) != {'fields', 'match', 'read_history_columns', 'history'}:
        raise RuntimeError('missing pinned functions')
    return ns['history'], fingerprints


def fixture(directory, case, settings):
    on, off, l_on, l_off, evolver = settings
    ks = [2.6944, 6.736]
    (directory/'on.log').write_text(''.join(
        f'Mode k={k}: switch on ncdm fluid approximation at tau=10\n' for k in ks))
    for name, af, lmax in [('on', on, l_on), ('off', off, l_off)]:
        ini = f'root = {name}\nncdm_fluid_approximation = {af}\n'
        if lmax is not None:
            ini += f'l_max_ncdm = {lmax}\n'
        if evolver is not None:
            ini += f'evolver = {evolver}\n'
        (directory/f'{name}.ini').write_text(ini)
        for i, k in enumerate(ks):
            t = np.geomspace(1, 1000, 81)
            a = np.geomspace(.001, .1, 81)
            c = -1.-np.log(t)/10
            d = .8*c
            if case == 'post_switch_delta' and name == 'off':
                d *= np.where(t>40, 1.2, 1.)
            X = np.column_stack((t, a, c, d, np.full_like(t, .02)))
            if case == 'exact_duplicate_row':
                X = np.insert(X, 11, X[10], axis=0)
            label = 'tau [Mpc]' if case == 'native_unit' else 'tau'
            with (directory/f'{name}_00_perturbations_k{i}_s.dat').open('w') as f:
                f.write(f'#scalar perturbations for mode k = {k} Mpc^(-1)\n')
                f.write(f'# 1:{label} 2:a 3:delta_cdm 4:delta_ncdm[0] 5:cs2_ncdm[0]\n')
                np.savetxt(f, X, fmt='%.17g')


def run(fn, case, settings):
    with tempfile.TemporaryDirectory() as td:
        p = Path(td)
        fixture(p, case, settings)
        try:
            result = fn(p)
            json.dumps(result, allow_nan=False)
            return {'outcome': 'finite', 'result': result}
        except Exception as e:
            return {'outcome': type(e).__name__, 'message': str(e).replace(td, '<fixture>')}


def main():
    helper = sys.argv[3] if len(sys.argv) > 3 else None
    old, old_fp = load(sys.argv[1], helper)
    new, new_fp = load(sys.argv[2], helper)
    rows = []
    for case, settings in {**ADVERSE, **VALID}.items():
        a, b = run(old, case, settings), run(new, case, settings)
        rows.append({'case': case, 'settings': settings, 'expected': 'reject' if case in ADVERSE else 'exact',
                     'old': a, 'new': b, 'exact': a.get('result') is not None and a['result'] == b.get('result')})
    summary = {'optimized': not __debug__, 'adverse': len(ADVERSE),
               'old_finite': sum(r['old']['outcome'] == 'finite' for r in rows if r['case'] in ADVERSE),
               'candidate_valueerror': sum(r['new']['outcome'] == 'ValueError' for r in rows if r['case'] in ADVERSE),
               'valid': len(VALID), 'valid_exact': sum(r['exact'] for r in rows if r['case'] in VALID)}
    print(json.dumps({'summary': summary, 'source_sha256': {'old': old_fp, 'new': new_fp}, 'rows': rows},
                     allow_nan=False, indent=2))
    if summary['old_finite'] != len(ADVERSE) or summary['candidate_valueerror'] != len(ADVERSE) or summary['valid_exact'] != len(VALID):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
