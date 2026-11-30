"""Conditional fixed-geometry Screened entropy-split scale regression."""
from decimal import Decimal as D, localcontext
from types import SimpleNamespace

import numpy as np
import pytest

from early_pole_live_pauli_gauge_moment_decay_reference import Cell
from early_pole_archived_cold_screened_elastic_reference import Screened


def geometry(strength):
    cells=[Cell(l,h,m,24) for m in (.05,.03) for l,h in ((.8,1.2),(1.2,1.6))]
    E=np.array([[c.ec,c.de] for c in cells])
    model=object.__new__(Screened)
    model.M=SimpleNamespace(cells=cells,shape=E,r=[slice(0,0),slice(0,2),slice(2,4)])
    packets=[(0,3,1,1.,1.4,1.35,.4,1.),(1,2,0,1.4,1.,1.05,.4,.7),
             (0,3,1,1.19,1.21,1.22,.05,2.),(1,2,0,1.22,1.18,1.19,.05,.5),
             (0,2,0,.95,1.1,.99,.06,.3),(1,3,1,1.35,1.45,1.30,.2,1.3)]
    ix=np.array([p[:3] for p in packets]).T
    u=np.array([[cells[i].basis(p[3+k]) for k,i in enumerate(p[:3])] for p in packets]).T
    pb,Q,W=np.array([[p[4],p[6],p[7]] for p in packets]).T
    model.graph=(ix,u,pb,Q,W)
    model.reject_E=0.;model.factor=1.;model.strength=strength;model.cut=.08
    return model,E


def fraction_reference(model,E,F):
    # Direct forward/reverse FD products conditional on represented event coordinates.
    def dec(x):return D.from_float(float(x))
    def fd(x):return 1/(1+(-x).exp())
    ix,u,pb,Q,W=model.graph
    val=E[ix,0]+E[ix,1]*u;ec=val[0]+val[1]-val[2]
    d=model.M.r[2];j=d.start+np.searchsorted(E[d,0]+E[d,1],ec)
    v=(ec-E[j,0])/E[j,1]
    p=model.M.cells[d.start].pfrombare(model.M.shape[j,0]+model.M.shape[j,1]*v)
    assert np.all((abs(v)<=1)&(abs(pb-p)<=Q)&(Q<=pb+p))
    ids=np.stack([*ix,j]);basis=np.stack([*u,v]);logits=F[ids,0]+F[ids,1]*basis
    with localcontext() as ctx:
        ctx.prec=100
        G=H=S=D(0)
        for t in range(W.size):
            x=list(map(dec,logits[:,t]));f=list(map(fd,x));vac=list(map(fd,[-a for a in x]))
            a=x[0]+x[1]-x[2]-x[3]
            forward=f[0]*f[1]*vac[2]*vac[3];reverse=f[2]*f[3]*vac[0]*vac[1]
            w=dec(W[t])*dec(model.strength);R=w*(forward-reverse)
            L=w*((forward-reverse)/a if a else forward)
            eq=dec(ec[t])-dec(val[1,t]);G+=L*eq*eq;H+=R*eq;S+=R*a
        return float(H*H/(G*S)) if S else 0.


PROFILES=[[[.3,.2],[-.8,-.1],[-.2,.15],[.4,-.05]],
          [[40.,.2],[36.,-.3],[-20.,.2],[0.,-.1]],
          [[40.,.2],[39.,-.3],[41.,.2],[38.,-.1]],
          [[190.,.2],[189.,-.3],[191.,.2],[188.,-.1]]]
EXPONENTS=[(-280,-240,-200,-170,-160,-150,-100,0,100,150,160,170,200,240,280),
           (-240,-200,-170,-150,-100,0,100,150,170,200,240),
           (-240,-200,-170,-150,-100,0,100,150,170,200,240),
           (0,50,150,200,280)]


@pytest.mark.parametrize('profile,exponent',[(i,e) for i,exps in enumerate(EXPONENTS) for e in exps])
def test_scale_invariant_fraction(profile,exponent):
    model,E=geometry(10.**exponent);F=np.asarray(PROFILES[profile])
    expected=fraction_reference(model,E,F)
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        result=model.collision(E,F,E,True)
    assert model.reject_E==0.
    assert result['conductance']>0. and result['entropy']>0.
    assert abs(result['heat_entropy_fraction']-expected)<1e-10


def test_zero_affinity_has_zero_fraction():
    model,E=geometry(1e-200);F=np.zeros((4,2))
    result=model.collision(E,F,E,True)
    assert result['conductance']>0. and result['entropy']==0.
    assert result['heat_entropy_fraction']==0.
