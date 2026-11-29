"""Adverse represented-energy tests for the exact massless support E*r >= x^2/4."""
from decimal import Decimal, localcontext

import numpy as np
import pytest

from two_mass_area import allowed_area


def reference(e0, e1, r0, r1, x):
    # Independent direct antiderivative in the other (E) coordinate, 160 digits.
    with localcontext() as ctx:
        ctx.prec = 160
        e0, e1, r0, r1, x = map(lambda v: Decimal.from_float(float(v)),
                                 (e0, e1, r0, r1, x))
        cut = x*x/4
        if e0 == e1 or r0 == r1 or e1*r1 <= cut:
            return Decimal(0)
        a = max(e0, cut/r1)
        c = min(e1, cut/r0) if r0 else e1
        part = r1*(c-a)-cut*(c/a).ln() if c > a else Decimal(0)
        full = (r1-r0)*max(Decimal(0), e1-max(e0, cut/r0)) if r0 else Decimal(0)
        return part+full


def near(x, r, k):
    with localcontext() as ctx:
        ctx.prec = 160
        e = float(Decimal.from_float(x)**2/(4*Decimal.from_float(r)))
    return (e-k*np.spacing(e), e+k*np.spacing(e),
            r-k*np.spacing(r), r+k*np.spacing(r), x)


@pytest.mark.parametrize('x,r', [(2.,1.),(.1,.13),(1.,.7),(3.,.37),(2.3,.41)])
@pytest.mark.parametrize('k', [1,2,4,16,1024,2**20])
def test_grazing_fraction_and_exchange(x,r,k):
    e0,e1,r0,r1,x = near(x,r,k)
    area = float(allowed_area(e0,e1,r0,r1,x,0.,0.))
    swapped = float(allowed_area(r0,r1,e0,e1,x,0.,0.))
    expected = float(reference(e0,e1,r0,r1,x))
    rect = (e1-e0)*(r1-r0)
    assert abs(area-expected)/rect < 3e-15
    assert abs(swapped-expected)/rect < 3e-15


@pytest.mark.parametrize('power',[8,16,24,28,32,40,48,50,51,52])
def test_small_positive_partial_area(power):
    e0,e1,r0,r1,x = .5,1.,1.,1.+2.**-power,2.
    expected = float(reference(e0,e1,r0,r1,x))
    assert expected > 0
    assert float(allowed_area(e0,e1,r0,r1,x,0.,0.)) == pytest.approx(expected,rel=3e-15,abs=0)


def test_full_empty_zero_and_broadcast():
    a = allowed_area([0.,1.,2.,1.],[.5,1.,3.,2.],0.5,1.,2.,0.,0.)
    assert a.shape == (4,)
    assert np.array_equal(a[:3],[0.,0.,.5])
    assert a[3] == pytest.approx(float(reference(1.,2.,.5,1.,2.)),rel=3e-15,abs=0)
    assert allowed_area(0.,0.,0.,0.,2.,0.,0.) == 0.


@pytest.mark.parametrize('x,e0,e1,r0,r1',[(float('nan'),1.,2.,1.,2.),
    (float('inf'),1.,2.,1.,2.),(2.,float('nan'),2.,1.,2.),(2.,1.,float('inf'),1.,2.)])
def test_nonfinite(x,e0,e1,r0,r1):
    with pytest.raises(ValueError):
        allowed_area(e0,e1,r0,r1,x,0.,0.)


def test_unrepresentable_positive_area_rejected():
    q = 2.**-600
    with pytest.raises(ArithmeticError):
        allowed_area(q,2*q,q,2*q,2*q,0.,0.)
    q = 2.**600
    with pytest.raises(ArithmeticError):
        allowed_area(q,2*q,q,2*q,2*q,0.,0.)


def test_positive_subnormal_area():
    q = 2.**-530
    assert allowed_area(q,2*q,q,2*q,2*q,0.,0.) == q*q
