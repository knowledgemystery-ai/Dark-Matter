"""Measure net fixed-bath supply against the retained equilibrium parent population."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad_vec
from scipy.special import expit, roots_legendre

from one_to_two_entropy_event_trial import model
from one_to_two_entropy_split_angle import quadrature, reset
from one_to_two_fixed_bath_late_rate_budget import SOURCE, exact_terminal
from one_to_two_partial_burst_control import daughter_seed
from one_to_two_q_first_frozen_seed import M
from one_to_two_q_first_geometry_fixture import build

CUTS=(0.,1.,2.,3.,4.,6.,9.,16.,26.)


def parent_density(p):
    en=np.hypot(p,M)
    dn=2/math.pi**2*p**2*expit(-en)
    return np.asarray([dn,dn*en])


def parent_band(a,b):
    r,err=quad_vec(parent_density,a,b,epsabs=1e-14,epsrel=1e-11)
    g,w=roots_legendre(128)
    x=(a+b+(b-a)*g)*.5
    independent=(b-a)*.5*np.sum(w*parent_density(x),axis=1)
    if err>2e-11*np.max(abs(r)) or np.max(abs(r/independent-1.))>2e-11:
        raise ArithmeticError('Independent equilibrium parent moment checks disagree')
    return r


def run(results):
    rb=np.asarray([parent_band(a,b) for a,b in zip(CUTS[:-1],CUTS[1:],strict=True)])
    total=rb.sum(axis=0)
    out=[]
    for family,refs in SOURCE.items():
        k=build(2) if family=='qE2' else reset(model(2),*quadrature(2))
        n=k.nq
        p=np.sqrt(k.parentE**2-M*M)
        if max(p)>CUTS[-1] or min(p)<CUTS[0]:
            raise ArithmeticError('Archive must use the same retained parent range')
        seed=daughter_seed(k,.99)
        for inp,t,steps in zip(refs,(.01,.02),(8000,16000),strict=True):
            y,h=exact_terminal(results,inp,t,steps)
            dm=k.phi_volume*y[:n]; donor=k.chi_volume*(y[n:]-seed)
            N=float(dm.sum()); E=float(np.dot(k.avg_q,dm+donor))
            if abs(N/donor.sum()-1.)>2e-8:
                raise ArithmeticError('Exact paired counts required for integrated parent supply')
            r,g,_=k.event(y); budget=np.asarray([r,r*k.parentE])
            bands=np.asarray([budget[:,(a<=p)&(p<b)].sum(axis=1) for a,b in zip(CUTS[:-1],CUTS[1:],strict=True)])
            if np.any(abs(bands.sum(axis=0)-budget.sum(axis=1))>2e-14*np.array([np.sum(g),np.dot(g,k.parentE)])):
                raise ArithmeticError('Signed band decomposition failed')
            out.append(dict(family=family,tGamma=t,source_sha256=h,
                            integrated_net_parent_number_supplied=N,integrated_net_parent_energy_supplied=E,
                            fraction_of_equilibrium_number=N/float(total[0]),fraction_of_equilibrium_energy=E/float(total[1]),
                            signed_number_derivative_by_parent_p=bands[:,0].tolist(),
                            signed_energy_derivative_by_parent_p=bands[:,1].tolist(),
                            local_number_derivative_over_equilibrium_band_number=(bands[:,0]/rb[:,0]).tolist()))
    return dict(scope='Global integrated net supply and endpoint band-resolved instantaneous contraction-rate proxies. Reservoir held fixed; no bandwise integrated depletion, refill model or physical validation.',
                parent_p_edges=list(CUTS),equilibrium_parent_number_energy=total.tolist(),
                equilibrium_parent_band_number_energy=rb.tolist(),cases=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('results',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
