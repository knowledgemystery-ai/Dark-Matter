"""Bounded controls for the true-event Heun driver; no physical rate claim."""
import numpy as np
import pytest
from true_event_fv_evolution_reference import evolve

Y=np.array([.25,.5,0.,0.,0.])
UP=np.array([np.inf,1.])
SCALE=np.ones(5)


def run(rhs,initial=Y,upper=UP,end=1.,accuracy=1e-6,scales=SCALE):
    return evolve(rhs,upper,initial,end,accuracy,scales)


def zero(y):
    return np.zeros_like(y)


def test_nonfinite_last_parent_debit_is_rejected():
    calls=0
    def rhs(y):
        nonlocal calls
        calls+=1
        out=zero(y)
        if calls==6:
            out[-1]=np.nan
        return out
    with pytest.raises(FloatingPointError):
        run(rhs)


@pytest.mark.parametrize('end',[-1.,np.nan,np.inf])
def test_invalid_requested_time(end):
    with pytest.raises(ValueError):
        run(zero,end=end)


@pytest.mark.parametrize('accuracy',[0.,-1.,np.nan,np.inf])
def test_invalid_error_tolerance(accuracy):
    with pytest.raises(ValueError):
        run(zero,end=0.,accuracy=accuracy)


@pytest.mark.parametrize('scales',[
    np.array([1.,1.,1.,1.,0.]),np.array([1.,1.,1.,1.,np.nan]),
    np.ones(4),np.array([1.,1.,1.,1.,np.inf]),
])
def test_invalid_error_scales(scales):
    with pytest.raises(ValueError):
        run(zero,end=0.,scales=scales)


@pytest.mark.parametrize('initial,upper',[
    (np.array([.25,1.1,0.,0.,0.]),UP),
    (np.array([-.1,.5,0.,0.,0.]),UP),
    (np.array([.25,.5,0.,0.,np.nan]),UP),
    (Y,np.array([np.nan,1.])),(Y,np.array([np.inf,-1.])),
    (Y,np.ones(1)),
])
def test_invalid_initial_state_at_zero_duration(initial,upper):
    with pytest.raises(ValueError):
        run(zero,initial=initial,upper=upper,end=0.)


def test_invalid_rate_shape():
    with pytest.raises(FloatingPointError):
        run(lambda y: np.array([0.]))


def test_finite_input_overflow_fails_closed():
    initial=Y.copy()
    initial[-1]=1e308
    with np.errstate(over='ignore',invalid='ignore'):
        with pytest.raises(FloatingPointError):
            run(zero,initial=initial)


def test_tiny_positive_time_is_not_reported_as_zero_steps():
    tiny=np.nextafter(0.,1.)
    end,count=run(lambda y:np.array([0.,0.,1.,0.,-1.]),end=tiny)
    assert count==[1,0,0]
    assert end[-3]==tiny and end[-1]==-tiny


def test_zero_time_with_valid_signed_ledger_is_noop():
    initial=Y.copy(); initial[-3:]=[2.,-1.,-1.]
    state,count=run(zero,initial=initial,end=0.)
    assert np.array_equal(state,initial) and count==[0,0,0]


def test_constant_signed_event_energy_and_equal_daughter_number():
    rate=np.array([.05,.05,2.,3.,-5.])
    state,count=run(lambda y:rate,end=.25)
    assert np.allclose(state,Y+.25*rate,rtol=0,atol=4e-16)
    assert abs(sum(state[-3:]))<4e-16
    assert count==[3,0,0]


def test_zero_rhs_ordinary_time_preserves_signed_ledger_and_state():
    initial=Y.copy(); initial[-3:]=[2.,-1.,-1.]
    state,count=run(zero,initial=initial)
    assert np.array_equal(state,initial) and count==[3,0,0]
