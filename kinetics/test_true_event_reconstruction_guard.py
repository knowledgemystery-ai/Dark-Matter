"""Synthetic regression controls for the conditional FV shell fit."""
import numpy as np
import pytest
from true_event_fv_evolution_reference import Reconstruction


def mesh(bose):
    return Reconstruction(np.array([1.,2.,3.]),.1,bose)


@pytest.mark.parametrize('bose',[False,True])
@pytest.mark.parametrize('invalid',[np.nan,np.inf,-1.])
def test_invalid_number(bose,invalid):
    r=mesh(bose)
    with pytest.raises(ValueError):
        r.solve(r.number*np.array([invalid,.1]))


@pytest.mark.parametrize('bose',[False,True])
@pytest.mark.parametrize('bad_shape',[(),(1,),(2,1)])
def test_shape(bose,bad_shape):
    r=mesh(bose)
    with pytest.raises(ValueError):
        r.solve(np.full(bad_shape,.01))


@pytest.mark.parametrize('bose',[False,True])
@pytest.mark.parametrize('fill',[1e-309,1e-310,1e-320])
def test_unresolved_tail(bose,fill):
    r=mesh(bose)
    with pytest.raises(ValueError):
        r.solve(r.number*fill)


@pytest.mark.parametrize('bose',[False,True])
def test_normalized_underflow(bose):
    r=Reconstruction(np.array([24.,48.]),.1,bose)
    with pytest.raises(ValueError):
        r.solve(np.array([np.nextafter(0.,1.)]))


def test_fermion_above_capacity():
    r=mesh(False)
    with pytest.raises(ValueError):
        r.solve(np.nextafter(r.number,np.inf))


@pytest.mark.parametrize('bose',[False,True])
@pytest.mark.parametrize('fill',[1e-300,1e-12,.001,.05])
def test_resolved_fit(bose,fill):
    r=mesh(bose)
    target,s=r.solve(r.number*fill)
    np.testing.assert_allclose(r.average(s),target,rtol=1e-9,atol=0)
    assert np.all(np.isfinite(s))


@pytest.mark.parametrize('bose',[False,True])
def test_endpoints(bose):
    r=mesh(bose)
    target,s=r.solve(r.number*np.array([0.,r.cap[1] if bose else 1.]))
    assert target[0]==0 and s[0]==0
    np.testing.assert_allclose(target[1],r.cap[1],rtol=4*np.finfo(float).eps,atol=0)
    assert np.isfinite(r.represented_energy(r.number*target,target,s,'sat-high'))


def test_bose_above_capacity_remains_conditional():
    r=mesh(True)
    target,s=r.solve(r.number*r.cap*2)
    np.testing.assert_allclose(target,2*r.cap)
    assert np.all(s==0)
