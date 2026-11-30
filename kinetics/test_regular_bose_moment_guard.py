"""Synthetic numerical controls, not physical BE/BEC predictions."""
import numpy as np
import pytest
from decimal import Decimal, localcontext
from fermion_two_moment_closure_reference import mesh
from regular_bose_two_moment_closure_reference import infer, occupation, test as historical_controls


def target(scale, negative):
    s,w,_,_=mesh(0.,1e-7,.1,96)
    a,b=(2*scale,-scale) if negative else (scale,scale)
    # Independent 80-digit evaluation of the represented nodes, weights and shape.
    with localcontext() as ctx:
        ctx.prec=80
        D=Decimal.from_float
        fs=[1/((D(a)+D(b)*D(float(x))).exp()-1) for x in s]
        n=sum(D(float(v))*f for v,f in zip(w,fs))
        k=sum(D(float(v))*D(float(x))*f for v,x,f in zip(w,s,fs))
        return s,w,float(n),float(k/n)

@pytest.mark.parametrize('scale',[1e-8,1e-10,1e-13,1e-14])
@pytest.mark.parametrize('negative',[False,True])
def test_unresolved_moment_raises(scale,negative):
    _,_,n,mean=target(scale,negative)
    with pytest.raises(ArithmeticError,match='unresolved represented BE moments'):
        infer(0.,1e-7,.1,n,mean,order=96)

@pytest.mark.parametrize('scale',[1.,1e-4,1e-6])
@pytest.mark.parametrize('negative',[False,True])
def test_resolved_return_matches_both_moments(scale,negative):
    s,w,n,mean=target(scale,negative)
    a,b=infer(0.,1e-7,.1,n,mean,order=96)
    f=occupation(a,b,s)
    assert a>0 and a+b>0
    assert abs(w@f/n-1)<=2e-8
    assert abs((w@(s*f)/n)/mean-1)<=2e-8

@pytest.mark.parametrize('fill',[float('inf'),float('nan')])
def test_nonfinite_fill_rejected(fill):
    with pytest.raises(ValueError):
        infer(0.,1e-7,.1,fill,.5)

def test_zero_slope_large_fill():
    s,w,_,_=mesh(0.,1e-7,.1,96)
    n=1e14
    a,b=infer(0.,1e-7,.1,n,float(w@s),order=96)
    assert b==0
    assert abs(w@occupation(a,b,s)/n-1)<2e-8

def test_original_benchmarks():
    result=historical_controls()
    assert len(result['cases'])==28
    assert result['max_independent_error']<2e-8
    assert result['normal_BE_impossibility_control_rejected']
