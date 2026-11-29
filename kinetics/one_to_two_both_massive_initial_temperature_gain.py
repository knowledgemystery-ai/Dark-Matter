"""Find where a colder Fermi seed permits positive initial event gain."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.special import expit

from one_to_two_both_massive_seed_threshold import Model,M,PMAX,UP,G,X,W


class AtXi(Model):
    def __init__(self,u,xi):
        super().__init__(u,.1-u)
        self.xi=xi
        self.min_e_over_parent=(self.star-(PMAX/UP)*self.p)/M
        self.critical_xi=1-self.min_e_over_parent
        self.no_positive_gain=xi>=self.critical_xi

    def density(self,q,gain):
        E,a,b,f=self.window(q)
        if f==0:return 0.
        z=a+(X+1)*b/2
        c=expit((E-z)/self.xi)
        if gain:
            return float(f*np.dot(W,expit(-z)-c)/2)
        return float(f*q*q/(2*math.pi**2)*np.dot(W,expit(-z)*(1-c))/2)

    def injection(self,positive_only):
        beta_required=(self.star-M*(1-self.xi))/self.p
        if positive_only and beta_required>=PMAX/UP:return 0.
        lo=0. if not positive_only or beta_required<=0 else M*beta_required/math.sqrt(1-beta_required**2)
        def f(p):
            E=math.hypot(M,p);e=E*self.star/M;w=p*self.p/M
            top=min(1.,((1-self.xi)*E-e)/w) if positive_only else 1.
            if top<=-1:return 0.
            c=-1+(X+1)*(top+1)/2
            F=expit((E-e-w*c)/self.xi)
            return p*p*M/E*expit(-E)*float(W@F)*(top+1)/4
        pts=[]
        if positive_only and -PMAX/UP<beta_required<0:
            s=-M*beta_required/math.sqrt(1-beta_required**2)
            if lo<s<PMAX:pts.append(s)
        return G/(2*math.pi**2)*quad(f,lo,PMAX,points=pts,epsabs=1e-14,epsrel=2e-9)[0]


def run():
    cases=[]
    for u in (.001,.05):
        rows=[];crit=AtXi(u,.99).critical_xi
        for xi in (.995,.99,.985,.98,.95):
            b=AtXi(u,xi);q,g=b.max_gain()
            N=b.injection(False);P=b.injection(True);D=b.momentum_number(b.maximum)
            if abs(N/D-1)>3e-7 or not 0<=P<=N:
                raise ArithmeticError('Independent q/E and angular source check')
            rows.append(dict(xi=xi,positive_gain_allowed_by_parent_cutoff=not b.no_positive_gain,
                q_peak=q if g>0 else None,sampled_refined_positive_local_gain_peak_per_width=max(g,0.),
                spontaneous_total=N,spontaneous_share_in_event_positive_gain_region=P/N))
        cases.append(dict(scalar_over_M=u,critical_seed_temperature_ratio=crit,rows=rows))
    return dict(scope='Initial frozen-fermi diagnostic. Kinematic permission and integrated event share are not finite-time amplification.',cases=cases)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
