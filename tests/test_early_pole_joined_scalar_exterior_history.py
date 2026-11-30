import math
import os
import importlib
import numpy as np
import pytest
from fractions import Fraction

integrate_samples = importlib.import_module(os.environ.get('HISTORY_MODULE','kinetics.early_pole_joined_scalar_exterior_history_reference')).integrate_samples
BANDS = [[1e-8,1e-6],[1e-6,1e-5],[1e-5,.001],[.001,.1],[.1,5.]]

def fixture(values, bands=BANDS):
    return dict(grid='fine',projection='steps',cases=[dict(exposure=t,rows=[dict(interval=b,net=n,scalar_energy_source=e) for b,(n,e) in zip(bands,values,strict=True)]) for t in (0.,.25,.5,1.)])

@pytest.mark.parametrize('tail', [0.,1e-6,-1e-6,1e-18,-1e-18,1e-30,-1e-30])
@pytest.mark.parametrize('cold', [1.,-1.])
def test_constant_exterior(tail,cold):
    values=[(0.,0.),(cold,2*cold),(tail,4*tail),(0.,0.),(0.,0.)]
    result=integrate_samples(fixture(values))
    for key in ('trap','pchip'):
        np.testing.assert_allclose(result['exterior_relative_to_cold'][key],[tail/cold,2*tail/cold],rtol=3e-15,atol=0.)

@pytest.mark.parametrize('tiny',[1.,-1.,1e-10])
def test_cancellation_among_exterior_bands(tiny):
    v=[(1e16,1e16),(1.,2.),(tiny,2*tiny),(-1e16,-1e16),(0.,0.)]
    expected=[float(sum(Fraction(x[k]) for j,x in enumerate(v) if j!=1)/Fraction(v[1][k])) for k in (0,1)]
    for val in integrate_samples(fixture(v))['exterior_relative_to_cold'].values():
        np.testing.assert_allclose(val,expected,rtol=1e-15,atol=0.)

def test_duplicate_cold():
    with pytest.raises(ValueError):
        integrate_samples(fixture([(1.,1.)]*5,BANDS[:2]+[BANDS[1]]+BANDS[3:]))

@pytest.mark.parametrize('zero',[(0.,1.),(1.,0.)])
def test_zero_cold(zero):
    with pytest.raises(ValueError):
        integrate_samples(fixture([(1.,1.),zero,(1.,1.),(1.,1.),(1.,1.)]))
