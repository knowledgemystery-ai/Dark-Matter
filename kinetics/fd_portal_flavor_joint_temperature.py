"""Local feasibility of jointly calibrating two baths and fixed-kernel flavor weights."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from boost_axis_elastic_heat_reference import integrate, leptons
from fd_portal_lepton_nullcline_cross import PositivePortal, at_force

PIN = 'b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'
SCALE = 1.e-4
STATES = ((.05, .8), (.6882487043, .8), (.05, 1.2), (.3, .8), (.3, 1.2), (.6882487043, 1.2))
TRUTH = np.array([.8, 1.15, 1.2, 0., 0.])


class Rule:
    def __init__(self, etas, fine):
        self.etas = etas
        self.p = PositivePortal((17, 44, 32) if fine else (13, 36, 26),
                                tail=70. if fine else 65.)
        self.n, self.cut = (28, 40.) if fine else (22, 35.)
        self.cache = {}

    def row(self, i, tv, td, eta_offset=0.):
        key = (i, float(tv), float(td), float(eta_offset))
        if key not in self.cache:
            t, r = STATES[i]
            eta = self.etas[t, r] + eta_offset  # No re-solving the archived null.
            s, d = t * np.exp(SCALE * tv), t*r * np.exp(SCALE * td)
            z, _ = at_force(s, d, eta, self.p)
            h = np.array([-integrate(s, d, eta, m, n=self.n, cut=self.cut) for m in leptons])
            self.cache[key] = np.stack((z[:, 0], z[:, 1] + h))
        return self.cache[key]

    def table(self, which, tv=0., td=0.):
        return np.concatenate([self.row(i, tv, td) for i in which])


def run(source):
    b = source.read_bytes()
    if sha256(b).hexdigest() != PIN:
        raise ValueError('Expected archived force points')
    eta = {(r['T_SM'], r['ratio']): r['solved']['number_eta']
           for r in json.loads(gzip.decompress(b))['rows'] if 'solved' in r}
    rules = [Rule(eta, False), Rule(eta, True)]
    whole = tuple(range(len(STATES)))
    norm = np.sum(abs(rules[0].table(whole)), axis=1)
    matrices = []
    fd_error = []
    for rule in rules:
        a = rule.table(whole)/norm[:, None]
        jsteps = []
        for h in (.02, .01):
            cols = []
            for v, d in ((h, 0.), (0., h)):
                cols.append((rule.table(whole, v, d) - rule.table(whole, -v, -d))
                            @ TRUTH[:3]/(2*h*norm))
            jsteps.append(np.column_stack((a, *cols)))
        fd_error.append(float(np.linalg.norm(jsteps[1] - jsteps[0], 2)))
        matrices.append(jsteps[-1])
    if max(fd_error) > 1e-7:
        raise ArithmeticError('Centered Jacobian resolution')

    def rows(which):
        return np.array([j for i in which for j in (2*i, 2*i+1)])

    def design(which, n):
        ids = rows(which)
        mm, rr = (a[ids, :n] for a in matrices)
        e = float(np.linalg.norm(rr-mm, 2))
        s = np.linalg.svd(mm, compute_uv=False)
        ss = np.linalg.svd(rr, compute_uv=False)
        threshold = max(e, *fd_error, 1e-12)
        return dict(indices=list(which), parameter_count=n, rank_above_controls=int(sum(s > threshold)),
                    singular=s.tolist(), fine_singular=ss.tolist(), refinement_norm=e,
                    resolved_all_parameters=bool(len(s) == n and s[-1] > threshold))

    pair = (0, 1)
    p1, p2 = design(pair, 4), design(pair, 5)
    candidates = [design((*pair, i), 5) for i in range(2, len(STATES))]
    best = max(candidates, key=lambda c: c['singular'][-1])
    chosen = tuple(best['indices'])
    held = tuple(i for i in whole if i not in chosen)
    x = np.array([.8, 1.15, 1.2, .4, -.6])
    if not (p1['resolved_all_parameters'] and p2['rank_above_controls'] == 4
            and best['resolved_all_parameters']):
        raise ArithmeticError('Expected rank contrast between two- and three-state designs')

    def predict(rule, which, v):
        return (rule.table(which, v[3], v[4])@v[:3])/norm[rows(which)]

    def fit(target, which, free, fixed_dark=0.):
        def full(q):
            return q if free == 5 else np.r_[q, fixed_dark]
        sol = least_squares(lambda q: predict(rules[0], which, full(q))-target,
                            np.r_[np.ones(3), np.zeros(free-3)],
                            bounds=([0., 0., 0.]+[-5.]*(free-3), [3.]*3+[5.]*(free-3)),
                            ftol=1e-13, gtol=1e-13, xtol=1e-13)
        if not sol.success:
            raise ArithmeticError(sol.message)
        return full(sol.x), float(np.linalg.norm(sol.fun))

    # Generate at an offset not used in either Jacobian. Deliberately fit with the
    # other integration rule so numerical discrepancies are not artificially zero.
    truth_best = predict(rules[1], chosen, x)
    found, error = fit(truth_best, chosen, 5)
    held_err = float(np.linalg.norm(predict(rules[0], held, found)-predict(rules[1], held, x)))
    fixed, fixed_err = fit(truth_best, chosen, 4, 0.)
    if error > 2e-6 or held_err > 2e-6 or np.max(abs(found-x)) > 2e-5:
        raise ArithmeticError('Cross-rule synthetic training and held-out recovery')

    # Exhibit actual nonlinear alternatives, not just a local null vector: hold
    # the wrong dark offset constant and compensate by fitting the other four.
    yy = predict(rules[1], pair, x)
    witnesses = []
    for td in (-.8, -.4):
        ww, ee = fit(yy, pair, 4, td)
        extra = float(np.linalg.norm(predict(rules[0], (chosen[-1],), ww) -
                                     predict(rules[1], (chosen[-1],), x)))
        if ee > 2e-6 or extra < 1e-4:
            raise ArithmeticError('Two-probe degeneracy must break on the third probe')
        witnesses.append(dict(parameters=ww.tolist(), pair_residual=ee, extra_probe_residual=extra))
    return dict(scope='Fixed-mediator synthetic local identifiability; eta known, shared log offsets only.',
                archived_input_sha256=PIN, temperature_log_scale=SCALE,
                states=[dict(T=t, ratio=r, eta=eta[t, r]) for t, r in STATES],
                jacobian_step_discrepancies=fd_error, pair_visible_only=p1, pair_two_offsets=p2,
                third_state_candidates=candidates, selected=best, held_indices=list(held),
                synthetic_parameters=x.tolist(), recovering_parameters=found.tolist(),
                joint_training_residual=error, joint_held_residual=held_err,
                wrong_fixed_dark_parameters=fixed.tolist(), wrong_fixed_dark_residual=fixed_err,
                two_state_witnesses=witnesses)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    print(json.dumps(run(p.parse_args().source), indent=2, allow_nan=False))
