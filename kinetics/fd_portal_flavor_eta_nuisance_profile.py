"""Profile a free fugacity shift per probe before ranking common portal parameters."""
import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from fd_portal_flavor_joint_temperature import PIN, SCALE, STATES, TRUTH, Rule

ETA_SCALE = 1.e-4


def run(source):
    b = source.read_bytes()
    if sha256(b).hexdigest() != PIN:
        raise ValueError('Expected archived force points')
    eta = {(r['T_SM'], r['ratio']): r['solved']['number_eta']
           for r in json.loads(gzip.decompress(b))['rows'] if 'solved' in r}
    rules = [Rule(eta, fine_rule) for fine_rule in (False, True)]
    whole = tuple(range(len(STATES)))
    normal = np.sum(abs(rules[0].table(whole)), axis=1).reshape(-1, 2)

    def current(rule, i, x, de=0.):
        return rule.row(i, *x[3:], ETA_SCALE*de)@x[:3]/normal[i]

    def get_blocks(rule, h):
        blocks = []
        for i in whole:
            n = rule.row(i, 0., 0.)/normal[i, :, None]
            u = np.eye(5)[3:]
            dt = [(current(rule, i, TRUTH+h*k)-current(rule, i, TRUTH-h*k))/(2*h) for k in u]
            de = (current(rule, i, TRUTH, h)-current(rule, i, TRUTH, -h))/(2*h)
            blocks.append((np.column_stack((n, *dt)), de))
        return blocks

    def project(blocks):
        modes = []
        for j, col in blocks:
            if np.linalg.norm(col) <= 1e-12:
                raise ArithmeticError('Need a resolved nuisance response for every probe')
            v = np.array([col[1], -col[0]])/np.linalg.norm(col)
            modes.append(v@j)
        return np.stack(modes)

    coarse, fine = [get_blocks(r, .01) for r in rules]
    reduced, controlled = project(coarse), project(fine)
    fd = float(np.linalg.norm(reduced-project(get_blocks(rules[0], .02)), 2))

    def design(which):
        ids = np.array(which)
        c = reduced[ids]
        s = np.linalg.svd(c, compute_uv=False)
        sc = np.linalg.svd(controlled[ids], compute_uv=False)
        rule_gap = float(np.linalg.norm(c-controlled[ids], 2))
        return dict(indices=list(which), singular=s.tolist(), fine_singular=sc.tolist(),
                    rule_gap=rule_gap, rank=int(sum(s > max(fd, rule_gap, 1e-12))))

    candidates = [design(q) for q in combinations(whole, 5)]
    full = design(whole)
    if full['rank'] < 5 or fd > 1e-7:
        raise ArithmeticError('Global-state profile must resolve all target columns')
    _, s, vh = np.linalg.svd(reduced, full_matrices=False)
    v = vh[-1]
    v *= np.sign(v[np.argmax(abs(v))])
    free_eta = [-float(e@(j@v)/(e@e)) for j, e in coarse]
    prof = np.concatenate([j@v+a*e for (j,e),a in zip(coarse, free_eta, strict=True)])
    unprof = np.concatenate([j@v for j,e in coarse])
    if abs(np.linalg.norm(prof)-s[-1]) > 1e-12:
        raise ArithmeticError('Orthogonal one-dimensional profile identity')

    # Exact nonlinear confirmation. One scalar optimizer per probe profiles its
    # own eta against both number and heat. No state is allowed to share data.
    nonlinear = []
    rule = rules[1]
    targets = [current(rule, i, TRUTH) for i in whole]
    for step in (.01, .005):
        results = []
        for sign in (-1, 1):
            x = TRUTH + sign*step*v
            obs, shifts = [], []
            for i in whole:
                def objective(de):
                    r = current(rule, i, x, de)-targets[i]
                    return float(r@r)
                # Bound the search broadly enough that profiling does not hit
                # an artificial bound; check the minimizer explicitly.
                ans = minimize_scalar(objective, bounds=(-5., 5.), method='bounded',
                                      options=dict(xatol=1e-9))
                if not ans.success or abs(ans.x) > 4.99:
                    raise ArithmeticError('Interior, resolved fugacity profile')
                obs.append(ans.fun)
                shifts.append(float(ans.x))
            results.append(dict(parameters=x.tolist(), nuisance_parameters=shifts,
                                residual_norm=float(np.sqrt(sum(obs))),
                                no_profile_norm=float(np.linalg.norm(
                                    [current(rule, i, x)-targets[i] for i in whole]))))
        nonlinear.append(dict(step=step, signs=results))
    if any(abs(k['residual_norm']/nonlinear[-1]['step']/s[-1]-1.) > .05
           for k in nonlinear[-1]['signs']):
        raise ArithmeticError('Finite perturbation should reproduce the weakest linear profile')

    # A shared nuisance is a different hypothesis: stack the column rather
    # than removing one observation at every state.
    shared = {}
    for name, which in (('three', (0, 1, 5)), ('six', whole)):
        w = np.concatenate([np.column_stack(coarse[i]) for i in which])
        ww = np.concatenate([np.column_stack(fine[i]) for i in which])
        sv = np.linalg.svd(w, compute_uv=False)
        gap = float(np.linalg.norm(w-ww, 2))
        shared[name] = dict(indices=list(which), singular=sv.tolist(), rule_gap=gap,
                            rank=int(sum(sv > max(gap, fd, 1e-12))))
    return dict(scope='Local synthetic profile; common bath offsets and free additive eta per state.',
                archived_input_sha256=PIN, temperature_log_scale=SCALE, eta_scale=ETA_SCALE,
                states=[dict(T=t, ratio=r, eta=eta[t,r]) for t,r in STATES], fd_operator_gap=fd,
                shared_eta=shared, three_probes_profiled=design((0, 1, 5)),
                five_probe_designs=candidates, all_six=full, weakest_direction=v.tolist(),
                exact_linear_profile=float(np.linalg.norm(prof)), unprofiled_linear=float(np.linalg.norm(unprof)),
                linear_nuisance_direction=free_eta, nonlinear=nonlinear)


if __name__ == '__main__':
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument('source', type=Path)
    print(json.dumps(run(arg.parse_args().source), indent=2, allow_nan=False))
