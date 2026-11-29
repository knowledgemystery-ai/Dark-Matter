"""Resolve gross elastic-event activity separately from its net heat."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

from boost_axis_elastic_heat_reference import integrate,leptons
from fd_number_heat_state_reference import evaluate
from fd_portal_qcd_window_switch_off import EOS
from fd_portal_tabulated_entropy_split_expansion import hubble
from sm_dark_entropy_exchange_reference import StandardModel

CORE='1f182c0ad4f5098ba32629f7635fd32aa2bebd7166ea5b14a292b9a70fee2324'


def run(eos, history):
    d=json.loads(history.read_bytes())
    b=json.dumps([d.get('live'),d.get('pointwise')],sort_keys=True,separators=(',',':')).encode()
    if sha256(b).hexdigest()!=CORE or sha256(eos.read_bytes()).hexdigest()!=EOS:
        raise ValueError('Exact lower-temperature history and EOS required')
    sm=StandardModel(eos)
    v=np.asarray(d['live'][::4])
    states=[]
    for x,T,e,ld,*_ in v:
        D=np.exp(ld)
        dark=evaluate(D,e,nodes=168)
        H=hubble(sm.state(T)[0],dark['rho'])
        data=[]
        for n,cut in ((22,35.),(29,41.)):
            both=[integrate(T,D,e,m,n=n,cut=cut,return_event_moments=True) for m in leptons]
            heat,stats=np.array([k[0] for k in both]),np.array([k[1] for k in both])
            A,M1,M2=stats.sum(axis=0)
            if abs(M1)>np.sqrt(A*M2)*(1+2e-14) or M1*(1/D-1/T)<-1e-100:
                raise ArithmeticError('Elastic flow sign or moment bound')
            data.append((np.r_[A,M1,M2],stats[:,0]/A))
        c,f=data
        order_error=np.max(abs(c[0]-f[0])/abs(f[0]))
        if order_error>5e-5:
            raise ArithmeticError(('Gross event moments not numerically resolved',x,order_error))
        A,M1,M2=f[0]
        states.append(dict(x=x,T=T,dark_T=float(D),dark_eta=e,event_rate=float(A),
                           event_frequency_for_average_dark_particle_per_log_a=float(A/(H*dark['n'])),
                           directed_heat_into_dark=float(M1),mean_energy_transfer_per_event=float(M1/A),
                           rms_energy_transfer_per_event=float(np.sqrt(M2/A)),
                           event_share_by_flavor=f[1].tolist(),order_error=float(order_error)))
    rate=np.array([t['event_frequency_for_average_dark_particle_per_log_a'] for t in states])
    activity=simpson(rate,x=v[:,0])
    e=abs(activity-simpson(rate[::2],x=v[::2,0]))
    if e>2e-7:
        raise ArithmeticError('Finite interval mean event frequency integral')
    return dict(scope='Finite charged-lepton vacuum elastic event rate; not a complete kinetic-thermalization calculation.',
                exact_history_core_sha256=CORE,eos_sha256=EOS,rows=states,
                integrated_events_per_instantaneous_mean_dark_particle=float(activity),
                time_panel_difference=float(e))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('eos',type=Path)
    p.add_argument('history',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
