"""Independent q-first continuous fixed-bath initial source, with no time evolution."""
import json
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq
from scipy.special import expit,roots_legendre

M=.1
P_HI=26.
E_HI=math.hypot(M,P_HI)
Q_MIN=M*M/(2*(E_HI+P_HI))
Q_MAX=(E_HI+P_HI)/2
CUT=.001


def emin(q):
    return q+M*M/(4*q)


def L(z):
    return np.log1p(np.exp(-z))


def coefficient(q,xi):
    l=emin(q)
    if not Q_MIN<q<Q_MAX: return 0.
    a=L(l)-L(E_HI)
    c=xi*(L((l-q)/xi)-L((E_HI-q)/xi)) if xi else 0.
    return 4*M*(a-c)/(q*q)


def local_direct(q,xi):
    a,b=emin(q),E_HI
    f=lambda E: expit(-E)-(expit(-(E-q)/xi) if xi else 0.)
    z,e=quad(f,a,b,epsabs=2e-15,epsrel=2e-12,limit=120)
    return 4*M*z/(q*q)


def spontaneous(xi,cut):
    def go(q):
        f=lambda E: expit(-E)*(expit((E-q)/xi) if xi else 1.)
        z,e=quad(f,emin(q),E_HI,epsabs=2e-15,epsrel=2e-12,limit=120)
        return z
    if not Q_MIN<cut<Q_MAX: raise ValueError('Cut inside the exact retained support only')
    v,e=quad(go,Q_MIN,cut,epsabs=1e-16,epsrel=2e-10,limit=160)
    return 4*M*v/(2*math.pi**2)


def lower_angular(m):
    z=min(roots_legendre(m)[0])
    p=min(P_HI,max(0.,-M*z/math.sqrt(1-z*z)))
    e=math.hypot(p,M)
    return (M*M/(e+p)+p*(1+z))/2


def peak(xi):
    q=np.geomspace(Q_MIN*(1+1e-8),Q_MAX*(1-1e-8),2047)
    y=np.asarray([coefficient(u,xi) for u in q])
    if xi==1.:
        if y.max()>0:raise ArithmeticError('Equal temperature on-shell seeded growth must be nonpositive')
        return dict(xi=xi,positive_peak=None)
    ix=int(y.argmax())
    x=minimize_scalar(lambda t:-coefficient(t,xi),bounds=(q[ix-1],q[ix+1]),method='bounded',options={'xatol':1e-16})
    if not x.success or x.fun>=0:
        raise ArithmeticError('Positive resolved initial peak required')
    z=float(x.x);v=-float(x.fun);r=local_direct(z,xi)
    err=abs(v/r-1)
    if err>2e-10:raise ArithmeticError('Direct independent E integral differs')
    zero=None
    if xi>0:
        j=next(i for i in range(ix+1,len(y)) if y[i]<0)
        zero=brentq(lambda z: coefficient(z,xi),q[j-1],q[j],xtol=1e-15)
    return dict(xi=xi,q_peak=z,rate_per_rest_decay=v,positive_to_negative_zero=zero,
                peak_exact_E_quadrature_relative_error=err)


def run():
    p=[peak(t) for t in (0.,.8,.95,.99,.999,1.)]
    q=p[3]['q_peak']
    orders=[]
    for g in (72,96,120,138,139,192,240):
        h=lower_angular(g)
        orders.append(dict(global_angle_nodes=g,min_direct_q=h,covers_peak=bool(h<=q)))
    if orders[2]['covers_peak'] or orders[3]['covers_peak'] or not orders[4]['covers_peak']:
        raise ArithmeticError('Compare geometric support, not merely Gaussian accuracy')
    return dict(scope='Frozen initial FD daughter, original T=1 massless daughter benchmark with exact p<=26, no time evolution or source correction.',
                support=[Q_MIN,Q_MAX],peaks=p,angular_direct_event_coverage=orders,
                spontaneous_under_q_001=[dict(xi=t,source_T3=spontaneous(t,CUT)) for t in (0.,.99)])


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
