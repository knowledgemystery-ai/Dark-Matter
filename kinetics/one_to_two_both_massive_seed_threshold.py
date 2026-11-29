"""Fixed-width vacuum seed diagnostic with both daughters massive."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import expit,roots_legendre

from one_to_two_massive_seed_gain import M,PMAX,UP,G,XI,integrate_number,peak

X,W=roots_legendre(32)


class Model:
    def __init__(self,scalar_ratio,gap):
        self.u=scalar_ratio; self.mu=M*scalar_ratio
        self.r=1-scalar_ratio-gap
        self.p=M/2*math.sqrt(gap*(2-gap)*(2*scalar_ratio+gap)*(2-2*scalar_ratio-gap))
        self.star=math.hypot(self.mu,self.p)
        self.maximum=(UP*self.p+PMAX*self.star)/M
        backward=((M*self.p)**2-(self.mu*PMAX)**2)/(M*(UP*self.p+PMAX*self.star))
        self.minimum=max(0.,backward)
        self.kink=abs(backward)
        self.cold_cut=.001
        self.no_positive_gain=self.mu**2/(self.star+self.p)/M>=1-XI-1e-15

    def window(self,q):
        E=math.hypot(q,self.mu)
        if q<self.minimum or q>self.maximum:
            return E,0.,0.,0.
        # Rationalized lower root and its unclipped difference with the upper root.
        a=M*(E*E+self.p*self.p)/(self.star*E+self.p*q)
        b=2*M*self.p*q/(self.mu**2)
        clip=max(0.,UP-a)
        span=min(b,clip)
        # Integral lengths normalized by q/p* remain finite as q or p* vanish.
        geometric=G*M**3/(E*self.mu**2)
        factor=geometric*(span/b if b>0 else float(a<UP))
        return E,a,span,factor

    def density(self,q,gain):
        E,a,b,f=self.window(q)
        if f==0:
            return 0.
        z=a+(X+1)*(b/2)
        if gain:
            y=(self.u-1)*z/XI if self.p==0 else (E-z)/XI
            return float(f*np.dot(W,expit(-z)-expit(y))/2)
        return float(f*q*q/(2*math.pi**2)*np.dot(W,expit(-z)*expit((z-E)/XI))/2)

    def momentum_number(self,cut):
        hi=min(cut,self.maximum)
        if hi<=self.minimum:return 0.
        pts=[self.kink] if self.minimum<self.kink<hi else None
        return quad(lambda q:self.density(q,False),self.minimum,hi,points=pts,
                    epsabs=8e-15,epsrel=2e-9)[0]

    def angular_number(self,cut):
        top=math.hypot(cut,self.mu)
        # The scalar at exact threshold has the parent's four-velocity.
        if self.p==0:
            lim=min(PMAX,cut*M/self.mu)
            def y(p):
                E=math.hypot(p,M)
                return p*p*M/E*expit(-E)*expit((1-self.mu/M)*E/XI)
            return G/(2*math.pi**2)*quad(y,0.,lim,epsabs=2e-14,epsrel=2e-10)[0]
        E,a,b,_=self.window(cut)
        ca=M*(E*E+self.p*self.p)/(self.star*E+self.p*cut)
        cb=ca+2*M*self.p*cut/self.mu**2
        knots=[] if cut>=self.maximum else sorted({math.sqrt(max(0.,(u-M)*(u+M))) for u in (ca,cb) if M<u<UP})
        def y(p):
            E=math.hypot(p,M)
            A=E*self.star/M; B=p*self.p/M
            stop=1. if cut>=self.maximum else min(1.,(top-A)/B)
            if stop<=-1:return 0.
            c=-1+(X+1)*(stop+1)/2
            direct=expit((E-A-B*c)/XI)
            return p*p*M/E*expit(-E)*float(np.dot(W,direct))*(stop+1)/4
        return G/(2*math.pi**2)*quad(y,0.,PMAX,points=knots,epsabs=5e-14,epsrel=5e-9)[0]

    def max_gain(self):
        if self.no_positive_gain:
            return None,0.
        low,hi=self.minimum,self.maximum
        scan=np.unique(np.r_[low,hi,self.kink,np.geomspace(max(low,1e-12),hi,2049)])
        k=int(np.argmax([self.density(q,True) for q in scan]))
        q=scan[k]
        if 0<k<len(scan)-1:
            x=minimize_scalar(lambda z:-self.density(z,True),bounds=(scan[k-1],scan[k+1]),
                              method='bounded',options={'xatol':1e-14})
            if x.success and -x.fun>self.density(q,True):q=x.x
        return float(q),self.density(q,True)

    def observe(self):
        cold=self.momentum_number(self.cold_cut); whole=self.momentum_number(self.maximum)
        c=self.angular_number(self.cold_cut); a=self.angular_number(self.maximum)
        diffs=[abs(v/w-1) for v,w in ((cold,c),(whole,a)) if w>0]
        if max(diffs)>3e-6:
            raise ArithmeticError(f'Direct angular number and q/E number disagree: {diffs}')
        q,val=self.max_gain()
        wr=lambda sign:2*self.p/M*((1+sign*self.r)**2-self.u**2)
        return dict(r=self.r,scalar_over_M=self.u,rest_scalar_momentum_over_T=self.p,
            q_of_max_gain_over_T=q,gain_per_prescribed_width=val,
            kinematic_bound_excludes_positive_gain=self.no_positive_gain,
            scalar_fixed_coupling_width_ratio=wr(1),pseudoscalar_fixed_coupling_width_ratio=wr(-1),
            scalar_fixed_coupling_gain_per_reference_width=val*wr(1),
            pseudoscalar_fixed_coupling_gain_per_reference_width=val*wr(-1),
            number_slope_per_width=whole,cold_q001_fraction=cold/whole,
            independently_integrated_cold_source=c,number_check_relative_errors=diffs)


def run():
    cases={}
    for u in (.001,.01,.05):
        x=[]
        for gap in (.05,.005,1e-5,1e-8):
            x.append(dict(gap_to_threshold=gap,**Model(u,gap).observe()))
        z=Model(u,0.)
        q,g=z.max_gain()
        exact=(G*M**3/(z.mu**3))*(expit(-M)-expit((z.mu-M)/XI))
        if abs(z.density(0.,True)-exact)>max(1e-8,2e-12*abs(exact)):
            raise ArithmeticError('Analytic zero-momentum limit must be reproduced')
        cases[str(u)]=dict(cases=x,threshold_limit=dict(r=z.r,peak_q_over_T=q,gain_per_width=g,
            zero_q_gain=exact,cold_q001_fraction=z.angular_number(.001)/z.angular_number(z.maximum)))
    tiny=Model(1e-9,.1-1e-9).observe()
    massless=integrate_number(.19)
    q,g,_=peak(.19)
    if abs(tiny['number_slope_per_width']/massless-1)>3e-6 or abs(tiny['gain_per_prescribed_width']/(g/.19**3)-1)>3e-6:
        raise ArithmeticError('Massless .9 reference must be recovered at tiny scalar mass')
    return dict(scope='Initial fixed-fermion local gain and spontaneous total only, no time integration. Exact threshold rows are formal per-width limits only.',cases=cases,tiny_scalar_ratio_anchor=tiny)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
