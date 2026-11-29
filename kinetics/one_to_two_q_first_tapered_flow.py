"""Finite fixed-bath trajectory on the admitted smooth 285-shell receiver."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from one_to_two_factorized_capacity_stage import FactorizedStage
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_cold_refinement import adapt, event_digest, static
from one_to_two_q_first_frozen_seed import peak, spontaneous

STATIC='e63b5123da93d4635d978b6f1463078b8542b0414b2ecf978900fc913cd6ad31'
STAGE='32208dafb49da178b5466ffdbcc8aa137f8c3ffbd8f6df6e945e94c3d5d4eeda'


def run(steps,static_receipt):
    b=static_receipt.read_bytes()
    if sha256(b).hexdigest()!=STATIC or sha256(Path(FactorizedStage.step.__code__.co_filename).read_bytes()).hexdigest()!=STAGE:
        raise ArithmeticError('Independent static admission and tested stage required')
    r=next(v for v in json.loads(b)['comparison'] if (v['cold_strength'],v['extra_warm_shells'])==(4,42))
    k=adapt(4,True,42);n=k.nq
    passed=static(k,spontaneous(.99,.001),peak(.99)['rate_per_rest_decay'])
    if any(r[key]!=val for key,val in passed.items()) or n!=285:
        raise ArithmeticError('Static proof must exactly match this tapered kernel')
    A=FactorizedStage(k); c=daughter_seed(k,.99); y0=np.r_[np.zeros(n),c]; y=y0.copy()
    w=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.avg_q]
    h=.02/steps; E=G=L=0.
    for _ in range(steps):
        u,e,g,d=A.step(y,h);v,ee,gg,dd=A.step(u,h)
        y=(y+v)/2
        E+=.5*h*(e+ee);G+=.5*h*(g+gg);L+=.5*h*(d+dd)
    N=float(np.dot(k.phi_volume,y[:n]));nc=float(np.dot(k.chi_volume,y[n:]-c))
    de=float(abs(np.dot(w,y-y0)-E)/G);dn=abs(N/nc-1.)
    if max(de,dn)>2e-8:
        raise ArithmeticError('Conserved full event moments did not reclose')
    return dict(scope='Accepted numerical tapered fixed-bath chart, not a continuum result.',
            receiving_shells=n,cold_subdivision_strength=4,added_warm_shells=42,static_sha256=STATIC,stage_sha256=STAGE,
            direct_event_sha256=event_digest(k),flow=dict(n_steps=steps,tGamma=.02,seed=.99,n_generated=N,relative_energy_reclosure=de,
            paired_number_relative_error=dn,integrated_gross_energy_removed_fraction=L/G,terminal_state=y.tolist()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('steps',type=int,choices=(8000,16000));p.add_argument('static_receipt',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
