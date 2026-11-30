"""Isolated finite-state admission regressions; not an evolved collision test."""
from types import SimpleNamespace

import numpy as np
import pytest

from cell_number_energy_realizability_reference import fd_bounds, moment
from paired_two_moment_fv_reference import Model


def fixture():
    m = Model.__new__(Model)
    m.q = np.array([0.1, 0.5, 1.0])
    m.n, m.b, m.gf = 2, 0.18, 4/(2*np.pi**2)
    k = m.q**2/(np.hypot(m.q, 0.08)+0.08)
    m.B = SimpleNamespace(lo=k[:-1], hi=k[1:])
    m.F = SimpleNamespace(number=m.gf*np.diff(m.q**3)/3)
    nb = np.array([0.01, 0.02])
    nf = 0.3*m.F.number
    kb = nb*(m.B.lo+m.B.hi)/2
    kf = np.array([0.3*m.gf*moment(a,b,m.b) for a,b in zip(m.q[:-1],m.q[1:])])
    return m, np.r_[nb,nf,kb,kf,-0.01]


@pytest.mark.parametrize('index', range(9))
@pytest.mark.parametrize('value', [np.nan, np.inf, -np.inf])
def test_reject_nonfinite_every_component(index, value):
    m, y = fixture()
    y[index] = value
    assert m.admissible(y) is False


@pytest.mark.parametrize('kind', ['short', 'long', 'matrix', 'complex', 'object'])
def test_reject_malformed_state(kind):
    m, y = fixture()
    y = {'short': y[:-1], 'long': np.r_[y,0.], 'matrix': y[:,None],
         'complex': y.astype(complex), 'object': y.astype(object)}[kind]
    assert m.admissible(y) is False


@pytest.mark.parametrize('ledger', [-1., 0., 1.])
def test_accept_finite_signed_ledger(ledger):
    m, y = fixture()
    y[-1] = ledger
    assert m.admissible(y) is True


def test_accept_empty_state():
    m, y = fixture()
    assert m.admissible(np.zeros_like(y)) is True


@pytest.mark.parametrize('index,value', [(0,-1.), (2,1.), (4,-1.), (6,1.)])
def test_preserve_existing_physical_bounds(index, value):
    m, y = fixture()
    y[index] = value
    assert m.admissible(y) is False
