"""Initial integrated gain under a small fermion chemical deficit."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

from one_to_two_both_massive_seed_threshold import M,PMAX,X,W
from one_to_two_both_massive_initial_temperature_gain import AtXi


class Deficit(AtXi):
    def __init__(self,xi,nu):
        super().__init__(.05,xi)
        self.nu=nu
        self.q0_parent=M*self.star/self.mu
        self.local_limit=max(0.,self.mu-(1-xi)*self.q0_parent)
        self.no_positive_gain=nu<=self.local_limit and xi>=1-self.mu/self.q0_parent

    def density(self,q,gain):
        E,a,b,f=self.window(q)
        if f==0:return 0.
        zz=a+(X+1)*b/2
        d=expit((E-zz-self.nu)/self.xi)
        if gain:return float(f*(W@(expit(-zz)-d))/2)
        return float(f*q*q/(2*math.pi**2)*(W@(expit(-zz)*(1-d)))/2)

    def min_energy_share_minus_deficit(self):
        p=PMAX if self.nu==0 else min(PMAX,M*self.p/self.nu)
        E=math.hypot(M,p)
        return (self.star-self.p*p/E)/M-self.nu/E,p

    def donor_number(self):
        def f(p):return p*p*expit(-(math.hypot(p,self.r*M)+self.nu)/self.xi)
        return quad(f,0,80,epsabs=1e-13,epsrel=1e-10)[0]


def run():
    cases=[]
    for xi in (.98,.99,1.):
        base=Deficit(xi,0.);nu=base.local_limit
        def allowed(z):
            return Deficit(xi,z).min_energy_share_minus_deficit()[0]-(1-xi)
        evt=0. if allowed(0)<=0 else (base.mu if abs(allowed(base.mu))<2e-14 else brentq(allowed,0,base.mu,xtol=1e-15))
        probes=[]
        for delta in (0.,(evt+nu)/2,nu,nu+2e-5):
            a=Deficit(xi,delta);q,g=a.max_gain()
            momenta=np.geomspace(1e-12,a.maximum*(1-1e-12),4097)
            if delta<=nu and max([a.density(0.,True)]+[a.density(z,True) for z in momenta])>2e-9:
                raise ArithmeticError('Independent finite q scan against analytic exclusion')
            if delta>nu and not a.density(0.,True)>0:
                raise ArithmeticError('Continuous positive neighborhood at the q=0 limit')
            probes.append(dict(chemical_deficit_over_bath_T=delta,positive_at_zero_q_limit=a.density(0.,True)>2e-9,
                 sampled_positive_gain_peak=max(0.,g),q_at_peak=q if g>0 else None,
                 donor_density_relative_to_same_T_zero_mu=a.donor_number()/base.donor_number()-1))
        cases.append(dict(xi=xi,exact_event_deficit_threshold=evt,exact_local_gain_deficit_threshold=nu,
             donor_fugacity_at_local_threshold=math.exp(-nu/xi),probes=probes))
    return dict(scope='Zero scalar seed, thermal mother and negative donor chemical potential, fixed vacuum event measure; no finite-time dynamics.',cases=cases)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args();print(json.dumps(run(),indent=2,allow_nan=False))
