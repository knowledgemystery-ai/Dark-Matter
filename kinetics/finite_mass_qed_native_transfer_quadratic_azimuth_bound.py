"""Use the transverse two-arm trace identity to tighten the azimuth-only budget."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import inf,nextafter
from pathlib import Path

import numpy as np

from finite_mass_qed_native_transfer_azimuth_bound import envelope,run as native_budget
from finite_mass_qed_native_transfer_azimuth_interpolation import run as canary

D=2
TARGET=Fraction(3,100000)


def tightened(n):
    if type(n) is not int or n<12 or n%2:
        raise ValueError('Require even full midpoint order >=12')
    # The exact original Fourier-tail function depends only on L=N-degree.
    # Its degree-eight L at n+6 is the quadratic L at n.
    return envelope(n+6)


def run(root):
    old=native_budget(root)
    p=root/'native-fine-transfer-azimuth-interpolation-2026-11-28.json'
    raw=p.read_bytes()
    a=json.loads(raw)
    if canary(root)!=a:
        raise ArithmeticError('Independent native transverse harmonic canary must replay')
    ratios=[]
    for x in a:
        z=np.abs(x['extended']['denominator_cleared_coefficients'])
        r=float(np.sum(z[D+1:])/z[0])
        if r>5e-14:
            raise ArithmeticError('Observed extended high-harmonic residue is incompatible with the exact identity')
        ratios.append(r)
    rows=[]
    for n in range(18,37,2):
        u=tightened(n)
        y=nextafter(float(u),inf)
        if Fraction(y)<=u:
            raise ArithmeticError('Outward rounded bound required')
        rows.append(dict(full_azimuth_order=n,bound=y,certifies_3e_minus_5_azimuth_only=u<TARGET))
    return dict(frozen_k=old['k'],frozen_pole_omega=old['omega'],frozen_daughter_mass=old['daughter_mass'],
                rho_exact_upper=old['fourier_radius_parameter_upper'],numerator_trigonometric_degree_upper=D,
                first_recorded_even_order_passing=min(r['full_azimuth_order'] for r in rows if r['certifies_3e_minus_5_azimuth_only']),
                prior_degree_eight_order=old['first_recorded_order_below_3e_minus_5'],
                extended_canary_high_harmonic_residues_normalized_to_constant=ratios,
                canary_sha256=sha256(raw).hexdigest(),rows=rows,
                scope='Exact-arithmetic azimuth truncation only; no floating, signed-net, cosine, energy, scalar-q, or whole-bridge guarantee.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path)
    a=p.parse_args()
    print(json.dumps(run(a.root),indent=2,allow_nan=False))
