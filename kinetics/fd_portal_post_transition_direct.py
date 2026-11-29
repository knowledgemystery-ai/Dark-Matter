"""Continue the controlled two-bath charged-lepton calculation below the EOS transition."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_direct_expansion_tracking_continuation import follow
from fd_portal_direct_late_tail_local_sources import sources
from fd_portal_fast_clock_tail_conserved_coordinates import integrate
from fd_portal_qcd_window_switch_off import EOS
from sm_dark_entropy_exchange_reference import StandardModel

SOURCE = '1b1b18a5f48cbfffafc955279f641f8300e2f09c0e6ec754dc01d8c84e9e4d8f'


def run(eos, prior):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(prior.read_bytes()).hexdigest()!=SOURCE:
        raise ValueError('Exact post-transition restart and normalized EOS needed')
    p = json.loads(prior.read_bytes())
    z = np.asarray(p['live'][-1])
    grid = z[0] + np.arange(13)*.108
    sm = StandardModel(eos)
    a = CombinedExpansion(sm,PositivePortal((13,36,26)),112)
    b = CombinedExpansion(sm,PositivePortal((17,44,32)),168)
    lo, l = follow(a,z,grid,'BDF',1e-10,maximum_step=.010)
    hi, h = follow(b,z,grid,'Radau',3e-11,maximum_step=.008)
    ext = integrate(b,z,grid,maximum_step=.010)
    ref = np.asarray([[r['log_a'],*r['state'],r['relative_entropy_added'],r['normalized_work'],
                       r['comoving_number_ratio']-1.] for r in ext])
    c = np.max(abs(lo-hi),axis=0)
    e = np.max(abs(hi[:,(0,1,2,3,5,6,7)]-ref),axis=0)
    if max(c)>2e-7 or max(e)>8e-8:
        raise ArithmeticError(('Unresolved continued direct FD result',c,e))
    drift = np.array([b.drift_chart(z[1:4],x-z[0]) for x in grid])
    sr = np.array([sources(b,j) for j in hi])
    sd = np.array([sources(b,[x,*u]) for x,u in zip(grid,drift,strict=True)])
    if min(np.min(sr[:,2]),np.min(sd[:,2])) < -1e-13:
        raise ArithmeticError('Nonnegative direct entropy')
    return dict(scope='Restricted finite homogeneous vacuum FD continuation, not a physical freezeout simulation.',
                input_sha256=SOURCE,eos_sha256=EOS,live=hi.tolist(),comparison=c.tolist(),
                independent_extensive_defect=e.tolist(),live_ledgers=[l.tolist(),h.tolist()],
                extensive_max_ledgers=np.max([r['entropy_energy_absolute_defects'] for r in ext],axis=0).tolist(),
                collisionless_invariant_chart=drift.tolist(),live_sources=sr.tolist(),local_frozen_sources=sd.tolist())


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
