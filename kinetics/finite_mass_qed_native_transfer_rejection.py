"""Diagnose a complete but rejected fine transfer bridge; never admit its rates."""
import argparse
from hashlib import sha256
import gzip
import json
from pathlib import Path

import numpy as np

from finite_mass_qed_native_scalar_bridge_receipt import panels, read, run as admit
from finite_mass_qed_native_transfer_sign_ledger import split

LIMIT = 3e-5


def run(root, cold):
    (ref,) = [row for row in json.loads(cold.read_text()) if row['grid'] == 'fine']
    old = np.asarray(ref['integrated_number_scalar_energy_and_excess_coefficients'])
    omega = ref['pole_omega']
    mass = (old[1, 0] - old[2, 0]) / old[0, 0]
    paths = [root / f'fine-transfer-bridge-{i}.jsonl.gz' for i in range(2)]
    a, b = [panels(f, 'fine', 'transfer-bridge', i, omega, mass)
            for i, f in enumerate(paths)]
    if a[0] != b[0] or len(a[0]) != 234:
        raise ArithmeticError('Not the original paired 234-panel topology')
    u, eu, nu, qu = split(a, paths[0], mass, omega)
    v, ev, nv, qv = split(b, paths[1], mass, omega)
    if nu != nv or qu != qv:
        raise ArithmeticError('Transfer sign groups differ across meshes')

    def relative(x, y):
        return abs(x-y)/np.maximum(np.maximum(abs(x), abs(y)), 1e-65)

    s, q, g = relative(a[1], b[1]), relative(a[2], b[2]), relative(u, v)
    reason = ('Unresolved bridge', 'fine', float(np.max(s)), float(np.max(q)))
    try:
        admit(root, cold, 'transfer-bridge', [0, 1], '.gz', ('fine',))
    except ArithmeticError as e:
        if e.args != (reason,):
            raise
    else:
        raise ArithmeticError('The original receipt did not reject; not this artifact')
    if max(reason[2:]) <= LIMIT:
        raise ArithmeticError('Rejection without a breached aggregate gate')

    c, d = [np.asarray([row['number_scalar_energy_and_centered_coefficients']
                         for row in read(f)]) for f in paths]
    y, z = [(omega-mass)*r[:, 0] - r[:, 2] for r in (c, d)]
    delta = abs(z-y)
    # Rank absolute contributions, not huge relative values in tiny panels.
    ranking = []
    for col in range(3):
        ids = sorted(range(len(delta)), key=lambda j: (-delta[j, col], j))
        total = float(delta[:, col].sum())
        ranking.append({
            'absolute_variation': total,
            'worst': [{'panel': j, 'q': a[0][j], 'signed_delta': float(z[j, col]-y[j, col])}
                      for j in ids[:10]],
            'top_10_absolute_fraction': float(delta[ids[:10], col].sum()) / total if total else 0.0,
            'normalized_total_variation': total / max(abs(a[2][col]), abs(b[2][col]), 1e-65),
        })
    return dict(status='rejected', grid='fine', scope=[.0015, .004], panels=234,
                mesh_orders=[[2, 4, 5, 12], [4, 8, 8, 18]], original_limit=LIMIT,
                columns=['gross_forward', 'gross_inverse', 'net_coefficient'],
                moment_rows=['number', 'scalar_energy', 'centered_scalar_energy'],
                moment_relative_drift=s.tolist(), charged_relative_drift=q.tolist(),
                aggregate_rejection=list(reason), charged_relative_drift_by_sign=g.tolist(),
                transfer_sign_panel_counts=nu, zero_transfer_q=qu,
                max_partition_closure_defect=max(eu, ev), charged_panel_ranking_by_column=ranking,
                archive_sha256={f.name: dict(gzip=sha256(f.read_bytes()).hexdigest(),
                                              jsonl=sha256(gzip.decompress(f.read_bytes())).hexdigest())
                                for f in paths},
                cold_reference_sha256=sha256(cold.read_bytes()).hexdigest())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--cold', type=Path, required=True)
    a = p.parse_args()
    print(json.dumps(run(a.root, a.cold), indent=2, allow_nan=False))
