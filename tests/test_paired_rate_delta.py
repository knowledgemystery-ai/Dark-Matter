"""Synthetic represented-rate controls, not physical collision runs."""
import ast
from fractions import Fraction
from math import fsum
import os
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

SOURCE=Path(os.environ.get('PAIRED_SOURCE',Path(__file__).resolve().parents[1]/'kinetics'/'early_pole_live_scalar_exterior_paired_difference_reference.py'))
TREE=ast.parse(SOURCE.read_text())
EVAL=next(n for n in ast.walk(TREE) if isinstance(n,ast.FunctionDef) and n.name=='evaluate')
HELPERS=[n for n in TREE.body if isinstance(n,ast.FunctionDef) and n.name=='_sum_rate_terms']


def replay(first,second,exterior,correction=None,slow_first=None,slow_second=None):
    first,second,exterior=map(lambda x: np.array(x,dtype=float),(first,second,exterior))
    linear=correction is not None
    correction=np.zeros(4) if correction is None else np.asarray(correction,dtype=float)
    joined=slow_first is not None
    calls=iter((slow_first,slow_second))
    def split(state,arm,*args):
        rates=np.array([first,np.zeros(4)]) if arm==0 else np.array([second,exterior])
        return rates,np.array([0.]),1.,correction.copy()
    ns=dict(np=np,fsum=fsum,C=SimpleNamespace(j0=2),initial=np.zeros(4),h0=4,
            w0=np.zeros(1),warm_slice=slice(8,9),split=split,anchor_pole=linear,
            gap_delta=lambda *args:0.,linearize_cold_pole=linear,cold_pole_relative_probe=5e-5,
            hard_probe_boost=None,joined=joined,other_slow=lambda _:np.asarray(next(calls),dtype=float),
            attribute_feedback=False)
    exec(compile(ast.Module(body=HELPERS+[EVAL],type_ignores=[]),str(SOURCE),'exec'),ns)
    got=ns['evaluate'](np.zeros(9))
    exact=[]
    for i in range(4):
        terms=[second[i],-first[i],exterior[i],correction[i]]
        if joined and i<2:
            terms.extend(float(row[i]) for row in slow_second)
            terms.extend(-float(row[i]) for row in slow_first)
        exact.append(float(sum(map(Fraction.from_float,map(float,terms)))))
    np.testing.assert_array_equal(got[4:8],exact)
    expected_base=first.copy()
    if joined:
        expected_base[:2]+=np.asarray(slow_first,dtype=float).sum(axis=0)
    np.testing.assert_array_equal(got[:4],expected_base)
    assert got[8]==0.


@pytest.mark.parametrize('scale',[2.**54,2.**80,1e100])
@pytest.mark.parametrize('sign',[-1.,1.])
def test_direct_three_terms(scale,sign):
    a=sign*scale
    replay([a,a,-a,-a],[1.,-1.,1.,-1.],[a,a,-a,-a])


@pytest.mark.parametrize('scale',[2.**54,2.**80,1e100])
def test_linear_correction(scale):
    replay([0.,0.,0.,0.],[scale,-scale,scale,-scale],[1.,1.,-1.,-1.],[-scale,scale,-scale,scale])


@pytest.mark.parametrize('scale',[2.**54,2.**80,1e100])
def test_joined_cross_channel(scale):
    replay([0.,0.,0.,0.],[scale,-scale,1.,-1.],[1.,-1.,0.,0.],
           slow_first=[[scale,-scale],[0.,0.],[0.,0.]],
           slow_second=[[0.,0.],[0.,0.],[0.,0.]])


@pytest.mark.parametrize('scale',[2.**54,2.**80,1e100])
def test_joined_within_channel(scale):
    replay([0.]*4,[0.]*4,[0.]*4,
           slow_first=[[scale,-scale],[0.,0.],[-scale,scale]],
           slow_second=[[1.,-1.],[0.,0.],[0.,0.]])


@pytest.mark.parametrize('joined',[False,True])
@pytest.mark.parametrize('linear',[False,True])
def test_ordinary_exact_control(joined,linear):
    replay([1.,2.,3.,4.],[4.,3.,2.,1.],[.5,.25,.125,.0625],
           [1.,-1.,2.,-2.] if linear else None,
           [[1.,2.],[3.,4.],[5.,6.]] if joined else None,
           [[2.,3.],[4.,5.],[6.,7.]] if joined else None)


def test_seeded_dyadic_controls():
    rng=np.random.default_rng(291130)
    for _ in range(100):
        a,b,c=rng.integers(-32,33,size=(3,4))/16
        d=rng.integers(-32,33,size=4)/16
        sf,ss=rng.integers(-32,33,size=(2,3,2))/16
        replay(a,b,c,d,sf,ss)
