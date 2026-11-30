"""Regression of the represented cumulative-trapezoid Bath.rate operator."""
import ast
import math
import os
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

# Exact constants and limits from pinned three_species_decay_onsager_reference
# and decay_scalar_ir_relaxation_reference; no EOS or collision-graph run.
M,m,mp,y=.1,.02,86e-9,.001
P=np.sqrt((M-m-mp)*(M+m+mp)*(M-m+mp)*(M+m-mp))/(2*M)
Es=(M*M-m*m+mp*mp)/(2*M)
width=y*y*((M+m)**2-mp*mp)*P/(8*np.pi*M*M)

def limits(p):
    assert p>=0.
    e=np.hypot(p,mp)
    lo=M*(Es*Es+p*p)/(e*Es+p*P)
    de=2*M*p*P/(mp*mp)
    return e,lo,de

source=Path(os.environ.get("DM_BATH_SOURCE",Path(__file__).with_name("tagged_scalar_nonthermal_bath_reference.py")))
tree=ast.parse(source.read_text())
node=next(n for n in tree.body if isinstance(n,ast.ClassDef) and n.name=="Bath")
namespace=globals().copy()
exec(compile(ast.Module(body=[node],type_ignores=[]),str(source),"exec"),namespace)
Bath=namespace["Bath"]

def represented(q,v):
    b=Bath.__new__(Bath)
    b.q=np.array(q,float)
    v=np.array(v,float)
    b.cell_means=(v[:-1]+v[1:])*.5
    b.interp_integral=-cumulative_trapezoid(v[::-1],b.q[::-1],initial=0.)[::-1]
    return b

def exact_integral(q,v,lo,d):
    F=lambda x:Fraction.from_float(float(x))
    a=F(lo); b=a+F(d)
    return float(sum(max(0,min(b,F(r))-max(a,F(l)))*(F(vl)+F(vr))/2
                     for l,r,vl,vr in zip(q[:-1],q[1:],v[:-1],v[1:])))

def check(b,p,expected):
    e,L,d=namespace["limits"](p)
    prefactor=4*width*M*M/(2*P*p*e)
    assert b.rate(p)==pytest.approx(prefactor*expected,rel=2e-13,abs=0.)

@pytest.mark.parametrize("lo,d",[(1.,1.),(3.,2**-55),(1.5,.5+2**-53),(3.75,.5),
    (4.,1.),(.25,.5),(.5,1.),(0.,10.),(2.,0.),(.5,1e-16),(np.nextafter(4.,0.),2**-54)])
def test_interval_controls(monkeypatch,lo,d):
    q=[1.,2.,3.,4.]; v=[1e-20,1e-20,1.,1.]
    # Preserve the binary lower endpoint even for the near-4 case.
    e=2**-54
    monkeypatch.setitem(namespace,"limits",lambda p:(e,lo+e,d))
    actual_lo=(lo+e)-e
    check(represented(q,v),1.,exact_integral(q,v,actual_lo,d))

def test_random_positive_intervals(monkeypatch):
    rng=np.random.default_rng(42)
    for _ in range(250):
        q=np.r_[.02,.02+np.cumsum(rng.uniform(.01,.3,16))]
        v=10**rng.uniform(-30,-1,len(q))
        lo=float(rng.uniform(-.2,q[-1]+.2)); d=float(10**rng.uniform(-20,1)); e=2**-54
        monkeypatch.setitem(namespace,"limits",lambda p:(e,lo+e,d))
        check(represented(q,v),1.,exact_integral(q,v,(lo+e)-e,d))

@pytest.mark.parametrize("T",[.018,.045,.09])
def test_real_limits_near_finite_support(T):
    qmax=float(np.hypot(90*T,m)); q=[m,qmax*.9,qmax]; v=[1e-12,1e-4,2e-5]
    b=represented(q,v)
    p=brentq(lambda p:limits(p)[1]-limits(p)[0]-qmax,1e-6,.01,xtol=1e-22)
    checked=0
    for _ in range(16):
        e,L,d=limits(p); lo=L-e
        if lo<qmax:
            assert lo+d>qmax
            check(b,p,exact_integral(q,v,lo,d))
            checked+=1
        p=np.nextafter(p,np.inf)
    assert checked>=8

class Eos:
    def state(self,T):return (1.,1.,1.)

@pytest.mark.parametrize("T",[.018,.045,.09])
@pytest.mark.parametrize("smooth",[False,True])
def test_nominal_grid_and_constructor(T,smooth):
    edges=np.linspace(0.,90.,18001); bins=edges*T
    centers=(edges[:-1]+edges[1:])*.5
    counts=np.exp(-centers)*np.diff(bins**3); counts/=counts.sum()
    row=dict(TF=T,scalar_differential_bins=edges,stable_normalized_counts=counts,stable_yields=[1e-9])
    b=Bath(row,Eos(),smooth)
    q=b.q.astype(np.longdouble)
    v=b(b.q).astype(np.longdouble)
    means=(v[:-1]+v[1:])*.5
    for p in np.geomspace(1e-7*T,3*T,180):
        e,L,d=limits(p); lo=np.longdouble(L-e); span=np.longdouble(d)
        overlap=np.maximum(0,np.minimum(q[1:],lo+span)-np.maximum(q[:-1],lo))
        check(b,p,float(np.sum(overlap*means)))
    assert b.rate(0.)==0.

@pytest.mark.parametrize("T",[.018,.045,.09])
def test_matched_fd_replaces_both_tables(T):
    # Execute the actual matched caller with a deliberately simple state stub.
    # Its thermodynamic root is NOT a physical EOS validation.
    from scipy.special import expit
    caller=Path(os.environ.get("DM_MATCHED_SOURCE",Path(__file__).with_name("expanding_tagged_injection_transport_reference.py")))
    node=next(n for n in ast.parse(caller.read_text()).body if isinstance(n,ast.FunctionDef) and n.name=="matched")
    ns=dict(np=np,brentq=brentq,state=lambda t,n:dict(rho=n*t,eta=-5.),C=0.,Bath=Bath,expit=expit)
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(caller),"exec"),ns)
    edges=np.linspace(0.,90.,18001); bins=edges*T
    centers=(edges[:-1]+edges[1:])*.5
    counts=np.exp(-centers)*np.diff(bins**3); counts/=counts.sum()
    row=dict(TF=T,scalar_differential_bins=edges,stable_normalized_counts=counts,
             stable_yields=[5e-10,5e-10],redshifted_means=[T,T])
    b,fn=ns["matched"](row,Eos())
    q=b.q.astype(np.longdouble); v=fn(b.q).astype(np.longdouble)
    means=(v[:-1]+v[1:])*.5
    for p in np.geomspace(1e-7*T,3*T,180):
        e,L,d=limits(p); lo=np.longdouble(L-e); span=np.longdouble(d)
        overlap=np.maximum(0,np.minimum(q[1:],lo+span)-np.maximum(q[:-1],lo))
        check(b,p,float(np.sum(overlap*means)))
