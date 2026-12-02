"""Pinned AST replay of focused history solver-log admission, not a native CLASS run."""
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
ADVERSE = ('off_missing', 'off_empty', 'off_five', 'off_seven', 'off_switch_probe',
           'off_switch_other_mode', 'off_swapped_on', 'off_partial_marker',
           'on_two_switches_only', 'on_five', 'on_seven', 'both_five')
VALID = ('nominal', 'explicit_default', 'native_unit', 'post_switch_signal',
         'different_switch_times', 'other_mode_on_switch', 'off_other_approximation')
LIMIT = 'unbound_plausible_off_log'


def load(focused, helper):
    ns = globals().copy()
    fingerprints = {}
    for path, names in [(helper, {'fields'}),
                        (focused, {'match', 'read_history_columns', 'history'})]:
        source = Path(path).read_text()
        for node in ast.parse(source).body:
            if isinstance(node, ast.FunctionDef) and node.name in names:
                excerpt = ast.get_source_segment(source, node)
                fingerprints[node.name] = hashlib.sha256(excerpt.encode()).hexdigest()
                exec(compile(excerpt, str(path), 'exec'), ns)
    if set(fingerprints) != {'fields', 'match', 'read_history_columns', 'history'}:
        raise RuntimeError('missing pinned functions')
    return ns['history'], fingerprints


def fixture(p, case):
    ks = [2.6944, 6.736]
    modes = [1., 1.5, 2., *ks, 8.]
    def log(count):
        return ''.join(f'evolving mode k={v}\n' for v in (modes + [9.])[:count])
    times = [9., 10.] if case == 'different_switch_times' else [10., 10.]
    switches = ''.join(f'Mode k={k}: switch on ncdm fluid approximation at tau={t}\n'
                       for k, t in zip(ks, times))
    on_n = 0 if case == 'on_two_switches_only' else 5 if case in ('on_five', 'both_five') else 7 if case == 'on_seven' else 6
    off_n = 0 if case == 'off_empty' else 5 if case in ('off_five', 'both_five') else 7 if case == 'off_seven' else 6
    on = log(on_n) + switches
    off = log(off_n)
    if case == 'off_switch_probe':
        off += switches.splitlines()[0] + '\n'
    elif case == 'off_switch_other_mode':
        off += 'Mode k=8: switch on ncdm fluid approximation at tau=10\n'
    elif case == 'off_swapped_on':
        off = on
    elif case == 'off_partial_marker':
        off += 'switch on ncdm fluid\n'
    elif case == 'off_other_approximation':
        off += 'switch on radiation streaming approximation\n'
    elif case == LIMIT:
        off = ''.join(f'evolving mode k={v}\n' for v in [10, 20, 30, 40, 50, 60])
    if case == 'other_mode_on_switch':
        on += 'Mode k=8: switch on ncdm fluid approximation at tau=10\n'
    (p/'on.log').write_text(on)
    if case != 'off_missing':
        (p/'off.log').write_text(off)
    for name, af in [('on', 2), ('off', 3)]:
        ini = f'root = {name}\nncdm_fluid_approximation = {af}\nl_max_ncdm = 36\n'
        if case == 'explicit_default':
            ini += 'evolver = 1\n'
        (p/f'{name}.ini').write_text(ini)
        for i, k in enumerate(ks):
            t = np.geomspace(1, 1000, 81)
            a = np.geomspace(.001, .1, 81)
            c = -1.-np.log(t)/10
            d = .8*c
            if case == 'post_switch_signal' and name == 'off':
                d *= np.where(t > 40, 1.2, 1.)
            X = np.column_stack((t, a, c, d, np.full_like(t, .02)))
            label = 'tau [Mpc]' if case == 'native_unit' else 'tau'
            with (p/f'{name}_00_perturbations_k{i}_s.dat').open('w') as f:
                f.write(f'#scalar perturbations for mode k = {k} Mpc^(-1)\n')
                f.write(f'# 1:{label} 2:a 3:delta_cdm 4:delta_ncdm[0] 5:cs2_ncdm[0]\n')
                np.savetxt(f, X, fmt='%.17g')


def run(fn, case):
    with tempfile.TemporaryDirectory() as td:
        p = Path(td)
        fixture(p, case)
        try:
            result = fn(p)
            canonical = json.dumps(result, allow_nan=False, sort_keys=True, separators=(',', ':'))
            return {'outcome': 'finite', 'result_sha256': hashlib.sha256(canonical.encode()).hexdigest()}
        except Exception as e:
            return {'outcome': type(e).__name__, 'message': str(e).replace(td, '<fixture>')}


def main():
    old, old_fp = load(sys.argv[1], sys.argv[3])
    new, new_fp = load(sys.argv[2], sys.argv[3])
    rows = []
    for case in (*ADVERSE, *VALID, LIMIT):
        a, b = run(old, case), run(new, case)
        rows.append({'case': case, 'old': a, 'new': b,
                     'exact': a.get('result_sha256') is not None and a == b})
    summary = {'optimized': not __debug__, 'adverse': len(ADVERSE),
               'old_finite': sum(r['old']['outcome'] == 'finite' for r in rows if r['case'] in ADVERSE),
               'new_valueerror': sum(r['new']['outcome'] == 'ValueError' for r in rows if r['case'] in ADVERSE),
               'valid': len(VALID), 'valid_exact': sum(r['exact'] for r in rows if r['case'] in VALID),
               'unbound_plausible_log_still_accepted': rows[-1]['exact']}
    print(json.dumps({'summary': summary, 'source_sha256': {'old': old_fp, 'new': new_fp}, 'rows': rows},
                     allow_nan=False, indent=2))
    if not (summary['old_finite'] == len(ADVERSE) == summary['new_valueerror'] and
            summary['valid_exact'] == len(VALID) and summary['unbound_plausible_log_still_accepted']):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
