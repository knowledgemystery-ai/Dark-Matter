"""Exact cell-number and energy checks; synthetic finite histograms, not EOS replay."""
import ast
import math
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import cumulative_trapezoid, quad
from scipy.interpolate import PchipInterpolator

m=.02

class Eos:
    def state(self,T):return (1.,1.,1.)

source=Path(os.environ.get("DM_BATH_SOURCE",Path(__file__).with_name("tagged_scalar_nonthermal_bath_reference.py")))
node=next(n for n in ast.parse(source.read_text()).body if isinstance(n,ast.ClassDef) and n.name=="Bath")
namespace=globals().copy()
exec(compile(ast.Module(body=[node],type_ignores=[]),str(source),"exec"),namespace)
Bath=namespace["Bath"]


def row(T,kind,fraction):
    # Same edge recipe as the injection producer, distinct synthetic weights.
    edges=np.r_[0.,np.geomspace(.005,90.,97)]
    c=(edges[:-1]+edges[1:])/2
    volumes=np.diff(edges**3)
    if kind=="broad":
        counts=np.exp(-c)*volumes
    elif kind=="peaked":
        counts=np.exp(-.5*(np.log(c/2)/.1)**2)*volumes
    else:
        counts=((c>.9)&(c<1.15))*volumes
    counts=counts/counts.sum()*fraction
    return dict(TF=T,scalar_differential_bins=edges,stable_normalized_counts=counts,stable_yields=[1e-10])


def moments(b,r):
    # Integrate the actual callable evaluated within each cell. Independent
    # volume factor and adaptive energy quadrature (no constructor grid).
    p=np.asarray(r["scalar_differential_bins"])*r["TF"]
    lo,hi=p[:-1],p[1:]
    weights=(hi-lo)*(hi*hi+hi*lo+lo*lo)/3
    obs=b(np.hypot((lo+hi)/2,m))
    ew=np.array([quad(lambda u:u*u*math.hypot(u,m),l,h,epsabs=1e-40,epsrel=1e-12)[0] for l,h in zip(lo,hi)])
    N=2/math.pi**2*math.fsum(obs*weights)
    rho=2/math.pi**2*math.fsum(obs*ew)
    counts=np.asarray(r["stable_normalized_counts"])
    expected_mean=math.fsum(counts*(ew/weights))/math.fsum(counts)
    return N,rho,expected_mean


@pytest.mark.parametrize("T",[.018,.045,.09])
@pytest.mark.parametrize("kind",["broad","peaked","narrow"])
@pytest.mark.parametrize("fraction",[1.,.97])
def test_cell_moments(T,kind,fraction):
    r=row(T,kind,fraction)
    b=Bath(r,Eos(),False)
    N,rho,mean=moments(b,r)
    n=sum(r["stable_yields"])
    # Preserve the existing convention of redistributing a missing fraction
    # over represented support; this does not recover physical exterior mass.
    assert N==pytest.approx(n,rel=3e-14,abs=0.)
    assert rho==pytest.approx(n*mean,rel=3e-14,abs=0.)
    assert b.relative_renormalization==pytest.approx(1/fraction,rel=3e-14,abs=0.)


@pytest.mark.parametrize("T",[.018,.045,.09])
def test_piecewise_support(T):
    r=dict(TF=T,scalar_differential_bins=[1.,2.,3.,4.],
           stable_normalized_counts=[.02,.49,.49],stable_yields=[1e-10])
    b=Bath(r,Eos(),False)
    vals=b(np.hypot(T*np.array([0.,.5,.99,1.5,2.5,3.5,4.1,10.]),m))
    assert np.array_equal(vals[[0,1,2,6,7]],np.zeros(5))
    assert np.all(vals[3:6]>0.)
    N,rho,mean=moments(b,r)
    assert N==pytest.approx(1e-10,rel=3e-14,abs=0.)
    assert rho==pytest.approx(1e-10*mean,rel=3e-14,abs=0.)


@pytest.mark.parametrize("T",[.018,.045,.09])
@pytest.mark.parametrize("smooth",[False,True])
def test_rate_table_matches_callable(T,smooth):
    b=Bath(row(T,"broad",1.),Eos(),smooth)
    v=b(b.q)
    assert np.allclose(b.cell_means,(v[:-1]+v[1:])*.5,rtol=3e-15,atol=0.)
    assert np.allclose(b.interp_integral,-cumulative_trapezoid(v[::-1],b.q[::-1],initial=0.)[::-1],rtol=3e-15,atol=0.)
    # Full represented table only, not a claim of exact continuous rate.
    assert b._supported_integral(float(b.q[0]),float(b.q[-1]))==pytest.approx(math.fsum(np.diff(b.q)*b.cell_means),rel=3e-14,abs=0.)
