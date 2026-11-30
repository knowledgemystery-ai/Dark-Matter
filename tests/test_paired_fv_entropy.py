"""Targeted manufactured controls; no physical evolution inferred."""
import os
import sys
from pathlib import Path
from decimal import Decimal, localcontext
import numpy as np
import pytest

# Normal repository import; isolated native class replay is optional for audit.
if os.environ.get("PAIRED_FV_AUDIT_SOURCE"):
    import ast
    src=Path(os.environ["PAIRED_FV_AUDIT_SOURCE"]).read_text()
    model=next(n for n in ast.parse(src).body if isinstance(n,ast.ClassDef) and n.name=="Model")
    ns={"np":np}
    exec(compile(ast.Module(body=[model],type_ignores=[]),"<pinned Model>","exec"),ns)
    Model=ns["Model"]
else:
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"kinetics"))
    from paired_two_moment_fv_reference import Model


def fixture(p=.5,f=.5,w=1.,j=.25,thermo=None,thermal="regular"):
    m=Model.__new__(Model)
    m.n=1
    m.i=m.j=np.array([0])
    m.e=np.array([.4]);m.r=np.array([.6]);m.eb=np.array([.3]);m.ef=np.array([.4])
    m.w=np.array([w]);m.parent=np.array([j]);m.thermal=thermal
    if thermo is None:
        # Exact expression for one-channel log gain/loss affinity plus the
        # parent energy debit; manufactured coefficients, not a fitted closure.
        thermo=1.+np.log(j/(1.-j))+np.log((1.-f)/f)+np.log((1.+p)/p)
    m.reconstruct=lambda y:(np.array([p]),np.array([f]),np.array([[thermo],[0.],[0.],[0.]]))
    return m


def exact_event(g,l):
    with localcontext() as ctx:
        ctx.prec=100
        a,b=Decimal.from_float(float(g)),Decimal.from_float(float(l))
        return float((a-b)*(a/b).ln())


def test_represented_positive_equilibrium():
    m=fixture()
    p,f,_=m.reconstruct(None)
    g,l=m.flux(p,f)
    assert g[0]==l[0] and g[0]>0
    assert m.entropy_check(None)==dict(entropy_production_event=0.,entropy_production_moment=0.,relative_identity_error=0.)


@pytest.mark.parametrize("p,f,j,w",[(.5,.25,.25,1.),(.5,.75,.25,1.),(2.,.125,.125,1e-200),(.25,.625,.625,1e100)])
def test_interior_against_decimal(p,f,j,w):
    m=fixture(p,f,w,j)
    pp,ff,_=m.reconstruct(None)
    g,l=m.flux(pp,ff)
    result=m.entropy_check(None)
    assert result["entropy_production_event"]==pytest.approx(exact_event(g[0],l[0]),rel=1e-12,abs=0.)
    assert result["relative_identity_error"]<2e-9


def test_near_equal_flux_log_cancellation():
    m=fixture()
    l=1e-100;g=np.nextafter(l,np.inf)
    d=g-l
    e=exact_event(g,l)
    assert e>0 and np.log(g)==np.log(l)
    m.flux=lambda p,f:(np.array([g]),np.array([l]))
    # Isolate the scalar entropy comparison with a separately supplied ledger.
    m.reconstruct=lambda y:(np.array([.5]),np.array([.5]),np.zeros((4,1)))
    m.project=lambda v:np.array([0.,0.,0.,0.,e])
    assert m.entropy_check(None)["entropy_production_event"]==pytest.approx(e,rel=1e-14,abs=0.)


def test_subnormal_relative_error_not_hidden_by_floor():
    m=fixture(.5,.25,1e-309,.25,thermo=1.)
    p,f,_=m.reconstruct(None);g,l=m.flux(p,f)
    e=exact_event(g[0],l[0])
    assert 0<e<2e-309 and m.project(g-l)[-1]==-(g-l)[0]
    with pytest.raises(ValueError,match="relative tolerance"):
        m.entropy_check(None)


def test_underflow_not_zero_equilibrium():
    m=fixture()
    l=1e-310;g=np.nextafter(l,np.inf)
    assert g>l and exact_event(g,l)==0.
    m.flux=lambda p,f:(np.array([g]),np.array([l]))
    with pytest.raises(ValueError,match="unresolved zero"):
        m.entropy_check(None)


@pytest.mark.parametrize("p,f,w,j,thermo,thermal",[
    (0.,1.,1.,.25,0.,"regular"),(0.,.5,1.,.25,0.,"regular"),
    (.5,1.,1.,.25,0.,"regular"),(.5,0.,1.,.25,0.,"regular"),
    (.5,.5,0.,.25,0.,"regular"),(.5,.5,np.nextafter(0.,1.),.25,0.,"regular"),
    (.5,.5,1.,0.,0.,"regular"),(.5,.5,np.inf,.25,0.,"regular"),
    (np.nan,.5,1.,.25,0.,"regular"),(.5,.5,1.,.25,np.inf,"regular"),
    (.5,.5,1.,.25,0.,True),(-.5,-.5,1.,.25,0.,"regular"),
])
def test_unresolved_or_invalid_channels_fail_explicitly(p,f,w,j,thermo,thermal):
    m=fixture(p,f,w,j,thermo,thermal)
    with pytest.raises(ValueError):
        m.entropy_check(None)
