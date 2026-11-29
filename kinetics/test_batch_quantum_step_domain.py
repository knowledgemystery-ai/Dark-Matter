"""Native regression controls for the illustrative batch Heun reference."""
import numpy as np
import pytest
from batch_quantum_step_reference import heun, run


def zero(u):
    return np.zeros_like(u)


@pytest.mark.parametrize('value', [np.nan, np.inf, -np.inf])
def test_nonfinite_bath_rhs(value):
    with pytest.raises(ValueError):
        heun(lambda u: np.array([0., value]), np.array([1.]), np.array([.5, 0.]), 1., 1e-4)


@pytest.mark.parametrize('value', [np.nan, np.inf, -np.inf])
def test_nonfinite_initial_bath(value):
    with pytest.raises(ValueError):
        heun(zero, np.array([1.]), np.array([.5, value]), 0., 1e-4)


@pytest.mark.parametrize('value', [-.1, 1.1, np.nan])
def test_invalid_initial_occupation_at_zero_time(value):
    with pytest.raises(ValueError):
        heun(zero, np.array([1.]), np.array([value, 0.]), 0., 1e-4)


@pytest.mark.parametrize('time,tol,step', [(-1.,1e-4,1.), (np.nan,1e-4,1.),
    (1.,np.nan,1.), (1.,np.inf,1.), (1.,1e-4,np.nan)])
def test_invalid_protocol(time,tol,step):
    with pytest.raises(ValueError):
        heun(zero, np.array([1.]), np.array([.5,0.]), time, tol, step)


def test_scalar_rhs_cannot_broadcast():
    with pytest.raises(ValueError):
        heun(lambda u: 0., np.array([1.]), np.array([.5,0.]), 1., 1e-4)


def test_nan_capacity_cannot_pass_zero_time():
    with pytest.raises(ValueError):
        heun(zero, np.array([np.nan]), np.array([.5,0.]), 0., 1e-4)


def test_nonfinite_second_stage_bath_rhs():
    def rhs(u):
        return np.array([.25, 0. if u[0]==.25 else np.nan])
    with pytest.raises(ValueError):
        heun(rhs, np.array([1.]), np.array([.25,0.]), 1., 1e-4)


def test_positive_subnormal_time_is_not_zero():
    t=np.nextafter(0.,1.)
    y,c=heun(lambda u: np.array([0.,-1.]), np.array([1.]), np.array([.5,0.]),t,1e-4)
    assert y[-1]==-t and c[0]==1


def test_unrepresentable_bath_integral_fails_closed():
    with np.errstate(over='ignore', invalid='ignore'):
        with pytest.raises(FloatingPointError):
            heun(lambda u: np.array([0.,1e308]),np.array([1.]),np.array([.5,0.]),2.,1e-4)


def test_valid_signed_ledger_and_zero_time():
    u=np.array([.5,-2.])
    y,c=heun(zero,np.array([1.]),u,0.,1e-4)
    assert np.array_equal(y,u) and c==(0,0,0)
    y,c=heun(lambda u: np.array([0.,-3.]),np.array([1.]),u,1.,1e-4)
    assert np.array_equal(y,np.array([.5,-5.])) and c==(1,0,0)


def test_native_network_replay():
    r=run()
    assert r['cells_per_species']==24 and r['allowed_node_pairs']==411
    assert [x['accepted'] for x in r['rows']]==[55,165,511]
    assert [x['rejected_bounds'] for x in r['rows']]==[3,3,3]
    assert [x['rejected_error'] for x in r['rows']]==[3,3,4]
    ref=[0.0005584846911568242,6.801169114734051e-05,7.054205797274449e-06]
    np.testing.assert_allclose([x['max_absolute_error_vs_dop853'] for x in r['rows']],ref,rtol=1e-9,atol=1e-15)
    assert max(x['energy_including_bath_residual'] for x in r['rows'])<2e-12
    assert max(x['pair_number_diff_residual'] for x in r['rows'])<2e-12
    assert r['equilibrium_drift_unrestricted_step']<1e-12
    assert r['equilibrium_drift_step_capped_at_p1']<1e-14
