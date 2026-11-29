"""Locate the local q-averaged frozen gain threshold without selecting a daughter seed."""
import argparse
import json
import math

import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.special import expit,roots_legendre

from one_to_two_both_massive_initial_temperature_gain import AtXi
from one_to_two_both_massive_seed_threshold import M,UP


def compare(u,order,nscan):
    m=AtXi(u,.99)
    x,w=roots_legendre(order)
    xi_exact=1-m.mu*m.mu/(m.star*M)
    _,a0,_,_=m.window(0.)
    if not 0<a0<UP:
        raise ArithmeticError('Zero-q parent witness must be in the retained domain')
    def coeff(q,xi):
        e,a,b,_=m.window(q)
        # The average, not the integral, is well-conditioned as the parent interval collapses.
        if b<=0 and not (m.minimum<=q<=m.maximum):raise ValueError('No parent support')
        E=a+(x+1)*b/2
        return float(np.dot(w,expit(-E)-expit((e-E)/xi))/2)
    def root(q):
        e,a,b,_=m.window(q)
        if a<=e:raise ArithmeticError('Positive daughter energy')
        aa=1-e/a;bb=1-e/(a+b)
        if b<=1e-12: return .5*(aa+bb)
        return brentq(lambda xi:coeff(q,xi),max(.001,aa-1e-10),min(1.,bb+1e-10),
                      rtol=8e-15,xtol=8e-15)
    end=m.maximum*(1.-2e-14)
    qvals=np.unique(np.r_[m.minimum,m.kink,end,np.geomspace(max(1e-13,m.minimum),end,nscan)])
    vals=np.array([root(float(q)) for q in qvals])
    if max(coeff(float(q),xi_exact) for q in qvals)>5e-13:
        raise ArithmeticError('Convex Fermi threshold check')
    i=int(np.argmax(vals));q=float(qvals[i]);xi=float(vals[i])
    if 0<i<len(vals)-1:
        z=minimize_scalar(lambda q:-root(q),method='bounded',bounds=(qvals[i-1],qvals[i+1]),
                          options={'xatol':2e-14})
        if z.success and -z.fun>xi:q=float(z.x);xi=float(-z.fun)
    E,a,b,_=m.window(q)
    if b>1e-9:
        F=lambda v:math.log1p(math.exp(-v))
        d=F(a)-F(a+b)-xi*(F((a-E)/xi)-F((a+b-E)/xi))
        if abs(d/b)>3e-11:raise ArithmeticError('Exact Fermi antiderivative disagrees with quadrature zero')
    if abs(xi-xi_exact)>2e-8 or not xi<=m.critical_xi+1e-12 or abs(coeff(q,xi))>3e-11:
        raise ArithmeticError('Integrated threshold must respect exact event cutoff')
    return dict(order=order,log_scan_nodes=nscan,largest_sampled_refined_xi=xi,q_at_estimate=q,
                extremizing_parent_window=[a,a+b],exact_event_cutoff=m.critical_xi,
                exact_integrated_Xi_threshold=xi_exact,zero_q_parent_energy=a0)


def run():
    out=[]
    for u in (.001,.05):
        a=compare(u,20,1025);b=compare(u,40,8193)
        drift=abs(a['largest_sampled_refined_xi']-b['largest_sampled_refined_xi'])
        if drift>2e-7:raise ArithmeticError('Independent order and q scan refinement')
        out.append(dict(scalar_over_M=u,drift=drift,checks=[a,b]))
    return dict(scope='Exact frozen q-averaged no-positive-gain threshold, and independent numerical checks. Not a dynamical onset.',
                cases=out)


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args();print(json.dumps(run(),indent=2,allow_nan=False))
