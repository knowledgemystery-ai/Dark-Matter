"""Nonlinear null response to flavor weights with the vacuum kernel held fixed."""
import argparse
import gzip
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from fd_portal_lepton_nullcline_cross import separated,PositivePortal,LABEL
from boost_axis_elastic_heat_reference import integrate,leptons

PIN='b01ec16d8e9f7d9d6b126ebee0d104f8679ca0ed96fe8cbdfc6a201ed60fe52a'


def family(T,R,root,kind,fine):
    d=T*R;beta=(d-T)/(d*T)
    p=PositivePortal((13,36,26) if fine else (11,30,22),tail=65. if fine else 60.)
    @lru_cache(maxsize=512)
    def channel(eta):
        x=separated(p,T,d,eta)
        h=np.array([-integrate(T,d,eta,m,n=22 if fine else 18,cut=35. if fine else 31.) for m in leptons])
        S=x[:,2]+beta*h
        if np.any(S<0) or min(beta*h)<0:
            raise ArithmeticError('Independent nonnegative per-flavor entropy')
        return x,h,S
    def witness(eta,w):
        z,h,S=channel(eta)
        F=float(w@z[:,0]);Q=float(w@(z[:,1]+h))
        E=float(w@S)
        if abs(E-(2*eta*F+beta*Q))>2e-12*max(E,1e-290):
            raise ArithmeticError('Exact entropy for any nonnegative attribution')
        return (F,Q,E,float(w@z[:,6]),float(w@(z[:,7]+abs(h))))
    one=np.ones(3)
    def current(eta):
        z,h,_=channel(eta)
        return z[:,0] if kind==0 else z[:,1]+h
    def solve(w,near):
        f=lambda x: float(w@current(x))
        a,b=near-1.,near+1.
        if not f(a)<0<f(b):
            a,b=near-5.,near+5.
        if not f(a)<0<f(b):raise ArithmeticError('Preserve the same local monotone branch')
        x=brentq(f,a,b,xtol=5e-14)
        v=witness(x,w)
        if not abs(v[kind])<5e-11*v[3+kind]:
            raise ArithmeticError('Exact signed cancellation at weighted root')
        return x,v
    eta,init=solve(one,root)
    if abs(eta-root)>3e-6:
        raise ArithmeticError('Recover the prior unweighted nonlinear null in both rules')
    c=current(eta)
    h=1e-4
    slope=float(np.sum(current(eta+h)-current(eta-h))/(2*h))
    if not slope>0:raise ArithmeticError('Positive local null slope')
    out=[]
    for i in (0,2):
        e=np.eye(3)[i]
        delta=.015
        loc=[solve(one+s*delta*e,eta)[0] for s in (-1,1)]
        diff=(loc[1]-loc[0])/(2*delta)
        exact=-c[i]/slope
        if abs(diff-exact)>max(1.3e-6,3e-3*abs(exact)):raise ArithmeticError('Implicit null susceptibility')
        ends=[]
        for w in (0.,2.):
            a,v=solve(one+(w-1)*e,eta)
            ends.append(dict(weight=w,eta=a,eta_change=a-eta,number_rate=v[0],combined_heat=v[1],entropy=v[2]))
        out.append(dict(flavor=LABEL[i],channel_current_at_total_null=c[i],implicit_derivative=exact,
                        centered_numeric_derivative=diff,modified_nulls=ends))
    return dict(original_eta=eta,original_entropy=init[2],local_slope=slope,attributions=out)


def run(source):
    b=source.read_bytes()
    if sha256(b).hexdigest()!=PIN:raise ArithmeticError('Exact archive of original roots')
    a={(r['T_SM'],r['ratio']):r['solved'] for r in json.loads(gzip.decompress(b))['rows'] if r['ratio']!=1}
    out=[]
    for T,R in ((.05,.8),(.3,1.2),(.6882487043,.8),(.6882487043,1.2)):
        z=a[T,R];c=[]
        for key,kind in (('number_eta',0),('combined_heat_eta',1)):
            low=family(T,R,z[key],kind,False)
            high=family(T,R,z[key],kind,True)
            rows=lambda v: [d['eta'] for x in v['attributions'] for d in x['modified_nulls']]
            e=max(abs(x-y) for x,y in zip(rows(low),rows(high),strict=True))
            if e>4e-6:raise ArithmeticError('Separate root convergence check')
            c.append(dict(null='number' if kind==0 else 'combined_heat',largest_refined_eta_difference=e,**high))
        out.append(dict(T=T,ratio=R,rows=c))
    return dict(scope='Weight attribution at fixed propagator and fixed original baths, not recomputing a physical width or a cosmological interaction.',
                original_nulls_sha256=PIN,states=out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path)
    print(json.dumps(run(**vars(p.parse_args())),indent=2,allow_nan=False))
