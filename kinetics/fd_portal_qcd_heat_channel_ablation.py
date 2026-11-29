"""Late matched-start ablation: retain number exchange while switching elastic heat off."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_direct_expansion_tracking_continuation import follow
from fd_portal_direct_late_tail_local_sources import sources
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_tabulated_entropy_split_expansion import Stage, hubble
from sm_dark_entropy_exchange_reference import StandardModel

PIN = '1b1b18a5f48cbfffafc955279f641f8300e2f09c0e6ec754dc01d8c84e9e4d8f'


def run(eos, reference):
    b = reference.read_bytes()
    if sha256(b).hexdigest() != PIN or sha256(eos.read_bytes()).hexdigest() != EOS:
        raise ValueError('Expected the matched-start exact direct and EOS references')
    a = json.loads(b)
    live = np.asarray(a['live'])
    off = np.asarray(a['off'])
    x = live[:,0]
    sm = StandardModel(eos)
    p = PositivePortal((13,36,26))
    q = PositivePortal((17,44,32))
    c = Stage(sm,p,112)
    d = Stage(sm,q,168)
    c0, c_ledger = follow(c,live[0],x,'BDF',2e-10,maximum_step=.008)
    d0, d_ledger = follow(d,live[0],x,'Radau',3e-11,maximum_step=.006)
    defect = np.max(abs(c0-d0),axis=0)
    if max(defect)>2e-7 or np.max(abs(d0[0]-live[0]))>2e-15:
        raise ArithmeticError('Matched-start ablation convergence')

    # Separate local vacuum contributions along the same accepted combined
    # state. Do not subtract two different histories to attribute a channel.
    both = CombinedExpansion(sm,q,168)
    local = []
    for i, L in enumerate(live):
        together = sources(both,L)
        direct = sources(d,L)
        isolated = together-direct
        T,e,ld = L[1:4]
        rhos = sm.state(T)[0]
        rhor = d.bath([e,ld])['rho']
        H = hubble(rhos,rhor)
        z0, _ = d.collision(T,np.exp(ld),e)
        z1, _ = both.collision(T,np.exp(ld),e)
        Qe = z1[1]-z0[1]
        s0 = d.entropy(0.,[.9,0.,np.log(.9)])
        elast_ledger = np.exp(3*x[i])*Qe*(1./T-np.exp(-ld))/(s0*H)
        prop = abs(elast_ledger-isolated[2])
        if max(prop,abs(isolated[0]))>2e-12 or isolated[2]<-1e-13:
            raise ArithmeticError('Elastic contribution violates heat ledger or changes number directly')
        local.append(dict(x=float(x[i]), source_combined=together.tolist(), source_timelike=direct.tolist(),
                          elastic_only=isolated.tolist(), elastic_entropy_identity_error=float(prop)))
    f = [5,6,7]
    return dict(scope='Matched vacuum charged-lepton rerun, holding initial two-bath state and EOS fixed.',
                source_sha256=PIN, eos_sha256=EOS, direct_defect=defect.tolist(),
                ablated_ledgers=[c_ledger.tolist(),d_ledger.tolist()],
                fields=['x','T_visible','eta_dark','log_T_dark','stored_reduced_force','entropy','work','count'],
                timelike_only=d0.tolist(), local_combined_channel_attribution=local,
                deltas_fields=['entropy','work','count'],
                live_change=(live[-1,f]-live[0,f]).tolist(),
                timelike_only_change=(d0[-1,f]-d0[0,f]).tolist(),
                collision_off_change=(off[-1,f]-off[0,f]).tolist(),
                combined_minus_timelike_same_restart=(live[-1]-d0[-1]).tolist())


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('reference',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
