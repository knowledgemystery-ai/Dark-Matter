"""A massive fermion, massless scalar, and live mother with independent energy means."""
import argparse
import json

import numpy as np
from scipy.special import expit

from one_to_two_massive_donor_event_stage import M, Trial
from one_to_two_q_first_live_parent import Closed


class MassiveClosed(Closed):
    def __init__(self,r=.9,parent_shells=216):
        k=Trial(M*r)
        k.M1_T=M
        super().__init__(k,parent_shells)
        self.r=r
        self.vol_energy=np.r_[k.phi_volume*k.avg_q,k.chi_volume*k.chi_energy,self.volume*self.en]

    def seed(self):
        return np.r_[self.k.seed(),expit(-self.en)]

    def balances(self,y):
        n=self.n;k=self.k
        return tuple(float(np.dot(x,w)) for x,w in ((y[:n],k.phi_volume),(y[n:2*n],k.chi_volume),
                 (y[2*n:],self.volume),(y,self.vol_energy)))


def observe(r):
    a=MassiveClosed(r);k=a.k;n=k.nq
    i=a.seed();x=i.copy();x[:n]=np.linspace(0.,4.,n)
    h,g,_=a.event(x);z,v,_=k.event(x[:2*n])
    held=float(np.max(abs(h-z)/np.maximum(g+v,1e-200)))
    b=np.r_[1/np.expm1(k.avg_q+.1),expit(.04-k.chi_energy),expit(-.06-a.en)]
    y,g,o=a.event(b)
    stationary=float(np.max(abs(y)/np.maximum(g,1e-200)))
    if o.any() or max(held,stationary)>3e-14:
        raise ArithmeticError('Held-parent rates and nonzero thermal chemical balance must recover exactly')
    x[:n:3]=0.
    for b in x[n:2*n],x[2*n:]:
        b[::3]=0.;b[1::3]=1.
    d,rr,gg=a.derivative(x);P,C,A,E=a.balances(d)
    er=[abs(P+A)/gg.sum(),abs(C+A)/gg.sum(),abs(E)/float(np.dot(gg,k.parentE))]
    if max(er)>5e-14 or min(d[x==0])<-1e-14 or max(d[n:][x[n:]==1])>1e-14:
        raise ArithmeticError('Both number invariants and massive energies must preserve inward faces')
    u,gross,loss=a.step(x,.001)
    P,C,A,E=a.balances(u-x)
    ep=[abs(P+A),abs(C+A),abs(E)]
    if max(ep)>2e-12 or min(u)<0 or max(u[n:])>1:
        raise ArithmeticError('Finite active capacity step must maintain three closed budgets')
    return dict(ratio=r,mother_shells=len(a.en),daughter_shells=n,events=len(k.wp),
                held_parent_relative_event_difference=held,common_fugacity_event_residual=stationary,
                independent_derivative_relative_count_energy_errors=er,limited_step_absolute_count_energy_errors=ep,
                stressed_limiter_fraction=loss/gross)


def run():
    return dict(scope='Static matched exact massive daughter closed parent, no trajectory or cosmological model.',
                cases=[observe(x) for x in (0.,.5,.9)])


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
