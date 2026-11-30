"""Synthetic smooth-bath closure tests, not an EOS or transport replay."""
import ast
import math
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import cumulative_trapezoid, quad
from scipy.interpolate import PchipInterpolator
from scipy.special import roots_legendre

SOURCE=Path(os.environ.get("DM_BATH_SOURCE",Path(__file__).with_name(
    "tagged_scalar_nonthermal_bath_reference.py")))
M,m,mp,y=.1,.02,86e-9,.001
P=np.sqrt((M-m-mp)*(M+m+mp)*(M-m+mp)*(M+m-mp))/(2*M)
Es=(M*M-m*m+mp*mp)/(2*M)
width=y*y*((M+m)**2-mp*mp)*P/(8*np.pi*M*M)

def limits(p):
    e=np.hypot(p,mp)
    return e,M*(Es*Es+p*p)/(e*Es+p*P),2*M*p*P/(mp*mp)

ns=dict(np=np,math=math,quad=quad,cumulative_trapezoid=cumulative_trapezoid,
        PchipInterpolator=PchipInterpolator,M=M,m=m,mp=mp,P=P,width=width,limits=limits)
node=next(n for n in ast.parse(SOURCE.read_text()).body
          if isinstance(n,ast.ClassDef) and n.name=="Bath")
exec(compile(ast.Module(body=[node],type_ignores=[]),str(SOURCE),"exec"),ns)
Bath=ns["Bath"]

class EOS:
    def state(self,T): return (1.,1.,1.)

PROFILES=("broad","peaked","narrow","edge_flat","edge_count","edge_triangle")

def make_row(T,profile):
    e=np.r_[0.,np.geomspace(.005,90.,97)]
    p=np.sqrt(e[:-1]*e[1:])
    if profile=="broad":
        c=p**3*np.exp(-p)
    elif profile in ("peaked","narrow"):
        sigma=.12 if profile=="peaked" else .055
        c=np.exp(-.5*(np.log(np.maximum(p,1e-100)/.3)/sigma)**2)
    else:
        c=np.zeros_like(p)
        if profile=="edge_flat":
            # Constant occupation over eight positive cells, sharp PCHIP endpoints.
            c[30:38]=np.diff(e**3)[30:38]
        elif profile=="edge_count": c[45:52]=1.
        elif profile=="edge_triangle": c[52:56]=[1.,2.,2.,1.]
    return dict(TF=T,scalar_differential_bins=e,stable_normalized_counts=c/c.sum(),
                stable_yields=[1e-10,0.])


def direct_moments(b):
    # Independent integration in physical p, not the implementation's log-p
    # adaptive quadrature. Split at each represented knot and call Bath(E).
    x,w=roots_legendre(128)
    lo=b.pp[:-1,None]; hi=b.pp[1:,None]
    p=(lo+hi)/2+(hi-lo)*x/2
    E=np.hypot(p,m)
    occupation=b(E)
    v=2/np.pi**2*(hi-lo)/2*w*p*p*occupation
    return math.fsum(v.ravel()),math.fsum((v*E).ravel())


@pytest.mark.parametrize("T",[.018,.045,.09])
@pytest.mark.parametrize("profile",PROFILES)
def test_smooth_number(T,profile):
    b=Bath(make_row(T,profile),EOS(),smooth=True)
    n,rho=direct_moments(b)
    assert abs(n/1e-10-1)<2e-10,(T,profile,n/1e-10)
    assert rho>=m*n


@pytest.mark.parametrize("T",[.018,.045,.09])
def test_constant_shape_analytic(T):
    b=Bath(make_row(T,"edge_flat"),EOS(),smooth=True)
    lo,hi=b.pp[0],b.pp[-1]
    f=float(b(np.array([np.hypot((lo+hi)/2,m)]))[0])
    n=2*f*(hi-lo)*(hi*hi+hi*lo+lo*lo)/(3*np.pi**2)
    assert abs(n/1e-10-1)<2e-12
    assert np.all(b(np.hypot([lo*.9,hi*1.1],m))==0.)


@pytest.mark.parametrize("profile",PROFILES)
def test_rate_table_matches_callable(profile):
    b=Bath(make_row(.045,profile),EOS(),smooth=True)
    v=b(b.q)
    assert np.allclose(b.cell_means,(v[:-1]+v[1:])*.5,rtol=2e-13,atol=0.)
    integral=math.fsum(np.diff(b.q)*b.cell_means)
    assert abs(b._supported_integral(b.q[0],b.q[-1]-b.q[0])/integral-1)<2e-13


@pytest.mark.parametrize("profile",PROFILES)
def test_shape_unchanged_up_to_scale(profile):
    b=Bath(make_row(.045,profile),EOS(),smooth=True)
    p=np.sqrt(b.pp[:-1]*b.pp[1:]); E=np.hypot(p,m)
    baseline=np.exp(b.curve(np.log(p)))
    actual=b(E)/b.normalization
    # Very dilute tails below 1e-290 are outside relative float64 control.
    ok=baseline>1e-290
    assert np.allclose(actual[ok],baseline[ok],rtol=2e-9,atol=0.)
