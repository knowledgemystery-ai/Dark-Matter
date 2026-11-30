"""Binary64 regression for the represented nonnegative prompt tail increment."""
from fractions import Fraction
import numpy as np
import pytest
import ast
from pathlib import Path

# Isolate the exact source function; no unrelated solver imports or data runs.
source=Path(__file__).with_name("warm_prompt_excess_energy_tail_reference.py")
node=next(n for n in ast.parse(source.read_text()).body
          if isinstance(n,ast.FunctionDef) and n.name=="tail_change")
ns={"np":np}
exec(compile(ast.Module(body=[node],type_ignores=[]),str(source),"exec"),ns)
tail_change=ns["tail_change"]


def reference(l,s,cut):
    l,s,cut=map(lambda x:Fraction.from_float(float(x)),(l,s,cut))
    return float(max(l+s-cut,0)-max(l-cut,0)-max(s-cut,0))


@pytest.mark.parametrize('cut',[.1,.3,.5,1.,1e-200,1e200,2.**-1022])
def test_threshold_adjacent(cut):
    hi=np.array([cut,np.nextafter(cut,0.),cut/2,np.nextafter(cut/2,0.),np.nextafter(cut/2,np.inf)])
    gap=np.maximum(cut-hi,0.)
    lo=np.stack([np.nextafter(gap,0.),gap,np.nextafter(gap,np.inf),np.full_like(gap,np.spacing(cut)/4),np.spacing(cut)*np.ones_like(gap)],axis=1)
    for a,b in [(hi[:,None],lo),(lo,hi[:,None])]:
        aa,bb=np.broadcast_arrays(a,b)
        ref=np.array([reference(x,y,cut) for x,y in zip(aa.ravel(),bb.ravel())]).reshape(aa.shape)
        np.testing.assert_array_equal(tail_change(a,b,cut),ref)


@pytest.mark.parametrize('cut',[0.,.1,.3,.5,1.,1e-300,1e300])
def test_positive_random_reference(cut):
    rng=np.random.default_rng(20261130)
    a=np.r_[0.,rng.lognormal(0,2,200),rng.uniform(0,2,200)*cut]
    b=np.r_[0.,rng.lognormal(0,2,200),rng.uniform(0,2,200)*cut]
    want=np.array([reference(x,y,cut) for x,y in zip(a,b)])
    np.testing.assert_array_equal(tail_change(a,b,cut),want)
    np.testing.assert_array_equal(tail_change(b,a,cut),want)


def test_finite_inputs_no_overflow():
    a=np.array([1e308,np.finfo(float).max,1e308,1e308]);b=np.array([1e308,1e308,1e-300,1.])
    with np.errstate(over='raise',invalid='raise'):
        np.testing.assert_array_equal(tail_change(a,b,1e308),[reference(x,y,1e308) for x,y in zip(a,b)])


def test_historical_grid_control():
    z=np.geomspace(1e-5,2.,101)
    l,s=np.meshgrid(z,z)
    for cut in (.1,.3,.5,0.7148213914435242):
        t=np.maximum(l+s-cut,0.)-np.maximum(l-cut,0.)-np.maximum(s-cut,0.)
        np.testing.assert_allclose(tail_change(l,s,cut),t,rtol=0.,atol=8e-16)
