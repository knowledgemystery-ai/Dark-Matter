"""Isolated signed reducer controls; manufactured chart/weights, not physical cells."""
import ast
import itertools
import math
import os
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.optimize import brentq
from scipy.special import roots_legendre

SOURCE = Path(os.environ.get('BAND_SOURCE', Path(__file__).resolve().parents[1] / 'kinetics/early_pole_joined_scalar_exterior_source_reference.py'))

class Cell:
    ec=0.; de=1.; m=0.
    @staticmethod
    def basis(p): return p-2.
    @staticmethod
    def pfrombare(e): return e+2.


def kernel(net_values):
    # Same positive geometry for each mocked daughter cell. Deliberately
    # overlapping cells isolate arithmetic; no physical partition claimed.
    def directed(a,b,fs):
        net=np.asarray(b,dtype=float)
        return np.maximum(net,0.),np.maximum(-net,0.),net,np.sign(net)
    scope=dict(np=np,math=math,brentq=brentq,roots_legendre=roots_legendre,
               directed_decay_weights=directed,G=4.,KAPPA=.0217)
    tree=ast.parse(SOURCE.read_text())
    node=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='band_kernel')
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(SOURCE),'exec'),scope)
    C=SimpleNamespace(M=SimpleNamespace(r=[None,slice(0,1),slice(1,1+len(net_values))],cells=[Cell()]*(1+len(net_values))))
    E=np.array([[4.,1.]]+[[3.5,1.]]*len(net_values))
    F=np.array([[0.,0.]]+[[v,0.] for v in net_values])
    return scope['band_kernel'],C,E,F


def exact_sum(values):
    return float(sum(map(Fraction.from_float,map(float,values)),Fraction()))


def reference(net_values,order):
    z,w=roots_legendre(order)
    pp=2.+z
    # Independent closed form for the stipulated linear chart, pp=dd, vD=1.
    E0=4.+z
    weights=w*pp*pp/(E0*(E0-.5))
    n=[np.full_like(w,v)*weights for v in net_values]
    scalar=exact_sum(np.concatenate(n)); energy=exact_sum(np.concatenate([np.full_like(w,v)*.5*weights for v in net_values]))
    moment=exact_sum(np.concatenate([v*z for v in n]))
    scale=4.*.0217*.05*((1.06*.05)**2)/(.5*.5)
    return np.array([scalar,energy])*scale,np.array([-scalar,-moment])*scale


@pytest.mark.parametrize('order',[2,8,12])
@pytest.mark.parametrize('values',list(itertools.permutations([1e16,1.,-1e16])))
def test_signed_cross_cell(values,order):
    fn,C,E,F=kernel(values)
    scalar,parent=reference(values,order)
    out,derivative,entropy=fn(C,E,F,.5,0.,1.,radial_order=order,ledger=True)
    np.testing.assert_allclose(out[2:],scalar,rtol=3e-15,atol=0.)
    np.testing.assert_allclose(derivative[0],parent,rtol=3e-15,atol=0.)
    assert entropy>=0.
    np.testing.assert_array_equal(fn(C,E,F,.5,0.,1.,radial_order=order),out)


@pytest.mark.parametrize('values',[[1.,2.,3.],[-1.,-2.,-3.],[1.,-1.],[0.,0.]])
def test_nonadversarial(values):
    fn,C,E,F=kernel(values)
    scalar,parent=reference(values,8)
    out,derivative,entropy=fn(C,E,F,.5,0.,1.,ledger=True)
    np.testing.assert_allclose(out[2:],scalar,rtol=3e-15,atol=0.)
    np.testing.assert_allclose(derivative[0],parent,rtol=3e-15,atol=0.)
    assert entropy>=0.
