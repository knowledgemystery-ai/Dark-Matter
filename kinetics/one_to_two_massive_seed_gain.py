"""Independent vacuum recoil scaling: occupation gain versus integrated startup number."""
import argparse
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
from scipy.special import expit

M=.1
PMAX=26.
UP=math.hypot(PMAX,M)
G=4.
XI=.99


def f_antidiff(x):
    return math.log1p(math.exp(-x))


def cold_range(x):
    return x+M*M/(4*x),UP


def integral_fermions(x,delta):
    lo,hi=cold_range(x)
    q=delta*x
    return ((f_antidiff(lo)-f_antidiff(hi))
            -XI*(f_antidiff((lo-q)/XI)-f_antidiff((hi-q)/XI)))


def occupation_gain_scaled(x,delta):
    return G*M/(x*x)*integral_fermions(x,delta)


def integrate_number(delta,bound=None):
    lo=M*M/(2*(UP+PMAX)); hi=(UP+PMAX)/2
    if bound is not None:
        hi=min(hi,bound/delta)
    if hi<=lo:return 0.
    def density(lx):
        x=math.exp(lx)
        a,b=cold_range(x)
        val=quad(lambda E:expit(-E)*expit((E-delta*x)/XI),a,b,
                 epsabs=2e-14,epsrel=2e-11)[0]
        return x*val
    return G*M/(2*math.pi**2)*quad(density,math.log(lo),math.log(hi),
                                         epsabs=2e-14,epsrel=2e-11)[0]


def peak(delta):
    lo,hi=math.log(M*M/(2*(UP+PMAX))),math.log((UP+PMAX)/2.)
    a=np.linspace(lo,hi,8193)
    z=np.array([occupation_gain_scaled(math.exp(t),delta) for t in a])
    i=int(np.argmax(z))
    if not 0<i<len(z)-1:
        raise ArithmeticError('Peak must be bracketed inside support')
    opt=minimize_scalar(lambda t:-occupation_gain_scaled(math.exp(t),delta),
                        bounds=(a[i-1],a[i+1]),method='bounded',
                        options={'xatol':1e-13})
    x=math.exp(opt.x);u,v=cold_range(x)
    witness=quad(lambda E:expit(-E)-expit((delta*x-E)/XI),u,v,
                 epsabs=2e-15,epsrel=3e-13)[0]
    mismatch=abs(witness/integral_fermions(x,delta)-1)
    if not opt.success or mismatch>3e-11:
        raise ArithmeticError('Peak Fermi antiderivative must match direct quadrature')
    return x,-opt.fun,mismatch


def run():
    out=[]
    for r in (0.,.5,.9,.99,1.):
        delta=(1-r)*(1+r)
        x,s,e=peak(delta)
        N=integrate_number(delta)
        out.append(dict(mass_ratio=r,delta=delta,J_scaled_peak=s,x_peak=x,
          q_peak=delta*x if delta else None,
          prescribed_width_peak=s/delta**3 if delta else None,
          scalar_peak_per_reference_width=s/(1-r)**2 if delta else None,
          pseudoscalar_peak_per_reference_width=s/(1+r)**2,
          initial_seeded_total_number_slope_per_width=N,
          initial_seeded_number_slope_q001=integrate_number(delta,.001) if delta else None,
          initial_seeded_number_slope_q003=integrate_number(delta,.003) if delta else None,
          Fermi_difference_quadrature_relative_residual=e))
    return dict(scope='Continuum initial instantaneous fixed-fermion gain only. r=1 is a rescaled limit, not a physical open channel at r=1.',
         model=dict(parent_M_over_T=M,max_parent_momentum_over_T=PMAX,fermion_seed_T_over_bath_T=XI,multiplicity=G),rows=out)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(run(),indent=2,allow_nan=False))
