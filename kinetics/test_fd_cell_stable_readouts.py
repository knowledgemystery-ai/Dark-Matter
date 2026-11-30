"""Readouts conditional on the returned FD logits; no full solver claim."""
from decimal import Decimal as D, localcontext
from types import SimpleNamespace
import numpy as np
import pytest
import early_pole_live_pauli_gauge_moment_decay_reference as mod


def reference(c,z):
    # Exact represented I, B, inv, w and rounded logits used in the caller.
    with localcontext() as ctx:
        ctx.prec=90
        d=lambda t:D.from_float(float(t))
        x=[d(t) for t in z@c.B]
        t=[(-abs(a)).exp() for a in x]
        g=[a/(1+a)**2 for a in t]
        I=[[d(a) for a in r] for r in c.I];B=[[d(a) for a in r] for r in c.B]
        V=[[sum(I[i][k]*g[k]*B[j][k] for k in range(len(x))) for j in range(2)] for i in range(2)]
        r=[sum(I[i][k]*g[k]*d(c.inv[k]) for k in range(len(x))) for i in range(2)]
        a,b=V[0];cc,e=V[1];det=a*e-b*cc
        derivative=[(r[0]*e-r[1]*cc)/det,(r[1]*a-r[0]*b)/det]
        S=sum(d(w)*((1+v).ln()+abs(l)*v/(1+v)) for w,v,l in zip(c.w,t,x))
        return np.array(derivative,float),float(S)


def check(c,fit):
    z,J,der,S=fit
    expect,entropy=reference(c,z)
    np.testing.assert_allclose(der,expect,rtol=2e-9,atol=1e-12)
    assert S==pytest.approx(entropy,rel=2e-13,abs=0.)


@pytest.mark.parametrize('z', [(-2,0),(-2,4),(-40,10),(-44,20),(-44,40),(-30,30),(30,2),(35,2),(37,2),(44,40),(0,44),(4,44),(-4,44)])
def test_actual_fit(z):
    c=mod.Cell(.45,.65,.05,12)
    fit=c.fit(c.initial(*z))
    check(c,fit)
    # Ordinary/dilute and strongly sloped (not all-saturated) fits must reclose.
    if z[0]<25 or abs(z[1])>=30:
        np.testing.assert_allclose(fit[0],z,rtol=1e-8,atol=1e-8)


@pytest.mark.parametrize('z', [(32,2),(35,2),(37,2),(38,4),(40,10),(44,40),(-40,10),(0,44),(-2,4)])
def test_frozen_root_conditional(z,monkeypatch):
    # Isolate readouts at a known finite logit. This is not a root solver test.
    c=mod.Cell(.45,.65,.05,12)
    t=np.asarray(z,float)
    monkeypatch.setattr(mod,'root',lambda *args,**kw:SimpleNamespace(x=t))
    Y=c.initial(*t)
    assert 0<Y[0]/c.W<1
    check(c,c.fit(Y))
