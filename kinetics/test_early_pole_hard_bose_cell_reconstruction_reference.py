"""Audit controls for the pinned finite-node hard Bose reconstruction."""
from decimal import Decimal, localcontext
import warnings

import numpy as np
import pytest

from early_pole_hard_bose_cell_reconstruction_reference import Cell, run


def oracle(cell, a, b):
    # Independent direct finite-node sum, not another root or quadrature.
    with localcontext() as ctx:
        ctx.prec=100
        D=Decimal.from_float
        a,b=D(float(a)),D(float(b))
        n=m=gauge=entropy=Decimal(0)
        for u,w,inv in zip(cell.u,cell.W,cell.inv):
            u,w,inv=map(lambda x:D(float(x)),(u,w,inv))
            f=1/((a+b*u).exp()-1)
            n+=w*f
            m+=w*u*f
            gauge+=w*f*inv
            # Use the exact BE identity s=(a+b*u)*f-log(1-exp(-a-b*u)).
            # ln(1+f) may round to zero at tiny f in Decimal100;
            # use a series here, whose remainder is below test precision.
            log1pf=f if f<Decimal('1e-80') else (1+f).ln()
            entropy+=w*((a+b*u)*f+log1pf)
        return np.array([float(n),float(m),float(gauge),float(entropy)])


@pytest.mark.parametrize('a,b',[(490.,120.),(500.,125.),(530.,140.),(550.,150.),(500.,0.)])
def test_dilute_representable_targets(a,b):
    cell=Cell(.5,.8)
    want=oracle(cell,a,b)
    target=cell.moments(cell.f(a,b))
    assert np.max(np.abs(target-want[:2]))/want[0]<2e-12
    aa,bb,gauge,derivative,entropy=cell.fit(target)
    got=oracle(cell,aa,bb)
    assert np.max(np.abs(got[:2]-want[:2]))/want[0]<2e-11
    assert abs(gauge/want[2]-1)<2e-11
    assert abs(entropy/want[3]-1)<2e-11
    assert np.all(np.isfinite(derivative))


@pytest.mark.parametrize('a,b',[(400.,376.),(500.,250.)])
def test_unresolved_tails_fail_closed(a,b):
    cell=Cell(.5,.8)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        target=cell.moments(cell.f(a,b))
        with pytest.raises(ArithmeticError):
            cell.fit(target)


@pytest.mark.parametrize('target',[[0.,0.],[1.,1.],[1.,float('nan')],
                                  [float('inf'),0.],[1.,0.,0.],[1.]])
def test_invalid_target_fails_explicitly(target):
    with pytest.raises(ValueError):
        Cell(.5,.8).fit(target)


def test_original_sixty_cases():
    rows=run()['rows']
    assert len(rows)==60
    assert max(abs(x['fit_relative']) for x in rows)<3e-8
    assert max(abs(x['gauge_derivative_relative']) for x in rows)<2e-7
    assert max(abs(x['entropy_derivative_relative']) for x in rows)<2e-6
