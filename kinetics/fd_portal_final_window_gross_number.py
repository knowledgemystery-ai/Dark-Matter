"""Track residual pair production and disappearance separately near the EOS floor."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from fd_number_heat_state_reference import evaluate
from fd_portal_combined_entropy_split_expansion import CombinedExpansion
from fd_portal_differential_reciprocity_reference import PositivePortal
from fd_portal_direct_expansion_tracking_continuation import follow
from fd_portal_direct_late_tail_local_sources import sources
from fd_portal_positive_tail_budget import mb_pair
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel
from timelike_portal_onsager_coverage_reference import mchi

PIN = '0daa7f9522725b4c4d23cfd4ef386b51d71d35a85bf1f6ffb164b054e9343f8a'


def run(eos, prior):
    if sha256(eos.read_bytes()).hexdigest()!=EOS or sha256(prior.read_bytes()).hexdigest()!=PIN:
        raise ValueError('Need exact supported lower-temperature restart and input EOS')
    p = json.loads(prior.read_bytes())
    start = np.asarray(p['live'][-1])
    model = StandardModel(eos)
    top = model.state(start[1])[2]
    stop = start[0]+np.log(top/model.state(.0107)[2])/3.
    x = np.linspace(start[0],stop,129)
    low = CombinedExpansion(model,PositivePortal((13,36,26)),112)
    fine = CombinedExpansion(model,PositivePortal((17,44,32)),168)
    a, al = follow(low,start,x,'BDF',9e-11,maximum_step=.014)
    b, bl = follow(fine,start,x,'Radau',3e-11,maximum_step=.011)
    delta = np.max(abs(a-b),axis=0)
    if max(delta)>2e-7 or b[-1,1]<.010 or np.max(np.diff(b[:,1]))>=0.:
        raise ArithmeticError(('Last finite window state or cross-rule resolution',delta,b[-1]))

    n0 = evaluate(.9,0.,nodes=168)['n']
    def rates(stage, state, order):
        time,T,e,ld=state[:4]
        D=np.exp(ld)
        rho=stage.bath((e,ld))['rho']
        pref=np.exp(3*time)/(n0*hubble(model.state(T)[0],rho))
        q=stage.p.moments(T,D,e)
        # q[3] is the visible incoming FD pair probability with the dark
        # vacancies. Adding the signed rate yields the reverse probability.
        gross=2*pref*np.array([q[3],q[3]+q[0]])
        upper=pref*np.array([mb_pair(T,order).sum(),np.exp(2*e)*mb_pair(D,order).sum()])
        if np.any(gross<=0.) or np.any(gross>upper*(1+2e-8)):
            raise ArithmeticError(('Positive forward and inverse envelopes',T,e,gross,upper))
        observed=sources(stage,state)
        if abs((gross[0]-gross[1])-observed[0])>2e-12*max(gross):
            raise ArithmeticError('Independent gross minus inverse current closure')
        return np.r_[gross,upper,observed,2*e+2*mchi*(1/T-1/D)]

    z=np.asarray([rates(fine,r,40) for r in b])
    w=np.asarray([rates(low,r,24) for r in a])
    columns=(0,1,2,3)
    I=simpson(z[:,columns],x=x,axis=0)
    II=simpson(z[::2,columns],x=x[::2],axis=0)
    J=simpson(w[:,columns],x=x,axis=0)
    errors=np.array([abs(I-II),abs(I-J)])
    ledger=float(b[-1,7]-b[0,7])
    if max(np.max(errors),abs(I[0]-I[1]-ledger))>1e-8:
        raise ArithmeticError(('Gross integration/ledger not resolved',I,II,J,ledger))
    return dict(scope='Separate gross vacuum FD count terms over finite window, not a final relic or freezeout proof.',
                prior_sha256=PIN,eos_sha256=EOS,
                fields=['gross_positive','gross_inverse','positive_MB_ceiling','inverse_MB_ceiling',
                        'net_count','dark_heat','entropy','affinity_at_pair_threshold'],
                live=b.tolist(),pointwise=z.tolist(),state_cross_rule=delta.tolist(),ledgers=[al.tolist(),bl.tolist()],
                gross_and_ceiling_integrals=I.tolist(),quadrature_and_mesh_errors=errors.tolist(),net_count_ledger=ledger)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('prior',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
