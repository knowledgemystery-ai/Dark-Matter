"""Check a formal collision multiplier of one half with an independent direct ODE."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from fd_portal_adiabatic_feedback_expansion import EOS, PIN
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_direct_expansion_tracking_continuation import follow
from sm_dark_entropy_exchange_reference import StandardModel

COEFF = '46ac553ca5b0f14016a189e95ce9ffd200c295e1a80337ade5b2a7db72b23a52'


class HalfStrength(CombinedExpansion):
    def collision(self, *args):
        r, s = super().collision(*args)
        return .5*r, .5*s


def run(eos, reference, coefficients):
    data = [x.read_bytes() for x in (eos,reference,coefficients)]
    if [sha256(x).hexdigest() for x in data] != [EOS,PIN,COEFF]:
        raise ValueError('Exact EOS, full-strength reference and feedback coefficients required')
    track = np.asarray(json.loads(data[1])['live'])
    rival = json.loads(data[2])['rules'][-1]
    sm = StandardModel(eos)
    m = HalfStrength(sm,PositivePortal((17,44,32)),168)
    a, ledgers = follow(m,track[0],track[:,0],'Radau',3e-11,maximum_step=.010)
    direct = a[-1,[7,5]]-a[0,[7,5]]
    z = np.asarray(rival['first'])
    w = np.asarray(rival['second'])
    first = .5*z
    second = first+.25*w
    error = abs(second-direct)
    raw = abs(first-direct)
    contraction = np.asarray(rival['second_error'])/error
    if max(ledgers)>2e-7 or np.any(error>.15*raw) or np.any(contraction<6.) or np.any(contraction>10.):
        raise ArithmeticError(('Independent half-strength trajectory or local cubic scaling',error,raw,contraction))
    return dict(scope='A mathematical multiplier on both rates, not a coupling or relic-density inference.',
                reference_sha256=PIN,coefficient_sha256=COEFF,eos_sha256=EOS,
                fields=['count','entropy'],direct=direct.tolist(),first=first.tolist(),second=second.tolist(),
                half_error=error.tolist(),error_contraction_from_full=contraction.tolist(),
                ledgers=ledgers.tolist(),half_trajectory=a.tolist())


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('reference',type=Path)
    p.add_argument('coefficients',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
