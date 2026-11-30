"""Isolated approximate-Jacobian checks, not a full physical solver replay."""
from decimal import Decimal, localcontext
from types import SimpleNamespace

import numpy as np
import pytest

from early_pole_screened_elastic_discrete_gradient_reference import approximate_jacobian


def fixture():
    # One supported event with four distinct cells and exact binary geometry.
    B=np.array([[1.,1.],[-.75,.75]])
    I=np.array([[.5,.5],[-.375,.375]])
    cells=[SimpleNamespace(B=B,I=I,pfrombare=lambda x: np.ones_like(x)) for _ in range(4)]
    M=SimpleNamespace(cells=cells,shape=np.ones((4,2)),r=[slice(0,0),slice(0,3),slice(3,4)])
    u=np.array([[.25],[-.25],[.25]])
    graph=(np.array([[0],[1],[2]]),u,np.ones(1),np.ones(1),np.ones(1))
    m=SimpleNamespace(M=M,graph=graph,factor=1.,strength=1.)
    G=np.array([[2.,.5],[3.,.5],[4.,.5],[1.,.5]])
    return m,G


def reference(F,dt,midpoint=False):
    # 90-digit reference: event derivatives computed from exact represented
    # inputs, with independently formed 1-f at high precision.
    with localcontext() as ctx:
        ctx.prec=90
        D=Decimal.from_float
        z=Decimal(0)
        one=Decimal(1)
        u=[D(.25),D(-.25),D(.25),D(-.25)]
        def occ(x):
            return one/(one+(-x).exp())
        logits=[D(float(F[j,0]))+D(float(F[j,1]))*u[j] for j in range(4)]
        A,B,C,E=map(occ,logits)
        a,b,c,e=[one-x for x in (A,B,C,E)]
        forward=A*B*c*e
        reverse=C*E*a*b
        delta=[forward*a+reverse*A,forward*b+reverse*B,
               -forward*C-reverse*c,-forward*E-reverse*e]
        basis=[[one,x] for x in u]
        signs=[-one,-one,one,one]
        out=[[z for _ in range(8)] for _ in range(8)]
        for i in range(4):
            for j in range(4):
                for r in range(2):
                    for s in range(2):
                        out[2*i+r][2*j+s]=-D(dt)*(D(.5) if midpoint else one)*signs[i]*basis[i][r]*delta[j]*basis[j][s]
        # I = B times quadrature weights .5 for the two nodes.
        for j in range(4):
            for x in (D(-.75),D(.75)):
                o=occ(D(float(F[j,0]))+D(float(F[j,1]))*x)
                node=[one,x]
                for r in range(2):
                    for s in range(2):
                        out[2*j+r][2*j+s]+=D(.5)*node[r]*o*(one-o)*node[s]
        return np.array(out,dtype=float)


@pytest.mark.parametrize('theta',[
    [0.,0.,0.,0.], [2.,-3.,1.,-.5], [-40.,-37.,-44.5,-42.],
    [37.,40.,44.5,42.], [40.,0.,-3.,2.], [0.,40.,2.,-3.],
    [0.,-3.,40.,2.], [0.,-3.,2.,40.],
])
@pytest.mark.parametrize('midpoint',[False,True])
def test_jacobian_against_decimal(theta,midpoint):
    m,G=fixture()
    F=np.column_stack([theta,[.25,-.5,.25,-.25]])
    kwargs=dict(F_mid=F,F_end=F) if midpoint else {}
    actual=approximate_jacobian(m,G,F,0,1.,np.ones((4,2)),**kwargs)
    expected=reference(F,1.,midpoint)
    assert np.isfinite(actual).all()
    np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=0.)


@pytest.mark.parametrize('theta',[37.,40.,44.9])
def test_susceptibility_no_event(theta):
    m,G=fixture()
    F=np.column_stack([np.full(4,theta),np.zeros(4)])
    actual=approximate_jacobian(m,G,F,0,0.,np.ones((4,2)))
    expected=reference(F,0.)
    assert np.all(np.diag(actual)>0.)
    nonzero=expected!=0.
    np.testing.assert_allclose(actual[nonzero],expected[nonzero],rtol=2e-13,atol=0.)
    # The two equal-occupation nodes cancel the off-diagonal moment exactly.
    # Bound only those mathematically zero entries by a row-scale roundoff;
    # nonzero entries still have zero absolute tolerance.
    for i in range(8):
        for j in range(8):
            if expected[i,j]==0.:
                if i//2==j//2:
                    assert abs(actual[i,j])<=4*np.finfo(float).eps*abs(expected[i,i])
                else:
                    assert actual[i,j]==0.


def reference_distinct(F,F_mid,F_end,dt,scales,normalization):
    """Independent 90-digit block chain rule at distinct represented states."""
    with localcontext() as ctx:
        ctx.prec=90
        D=Decimal.from_float
        one=Decimal(1)
        u=[D(.25),D(-.25),D(.25),D(-.25)]
        def occ(x):
            return one/(one+(-x).exp())
        def nodal(state,j,x):
            return occ(D(float(state[j,0]))+D(float(state[j,1]))*x)
        def block(state,j):
            nodes=[D(-.75),D(.75)]
            w=[D(.5)*nodal(state,j,x)*(one-nodal(state,j,x)) for x in nodes]
            return [[sum(w),sum(wi*x for wi,x in zip(w,nodes))],
                    [sum(wi*x for wi,x in zip(w,nodes)),sum(wi*x*x for wi,x in zip(w,nodes))]]
        A,B,C,E=[nodal(F,j,x) for j,x in enumerate(u)]
        forward=A*B*(one-C)*(one-E)
        reverse=C*E*(one-A)*(one-B)
        delta=[forward*(one-A)+reverse*A,forward*(one-B)+reverse*B,
               -forward*C-reverse*(one-C),-forward*E-reverse*(one-E)]
        ends=[block(F_end,j) for j in range(4)]
        transformed=[]
        for j in range(4):
            a,b=block(F_mid,j)[0]
            _,d=block(F_mid,j)[1]
            det=a*d-b*b
            # The event covector is [1,u] S_mid^{-1} S_end.
            left=[(d-u[j]*b)/det,(-b+u[j]*a)/det]
            transformed.append([sum(left[t]*ends[j][t][s] for t in range(2)) for s in range(2)])
        out=np.empty((8,8))
        for i in range(4):
            for j in range(4):
                for r in range(2):
                    for s in range(2):
                        dep=([-one,-one,one,one][i])*([one,u[i]][r])
                        val=(ends[i][r][s] if i==j else Decimal(0))
                        val-=D(dt)*D(.5)*D(normalization)*dep*delta[j]*transformed[j][s]
                        out[2*i+r,2*j+s]=float(val/D(float(scales[i,r])))
        return out


@pytest.mark.parametrize('theta',[
    [0.,1.,-2.,.5], [37.,40.,44.,42.], [40.,-2.,1.,-3.],
    [0.,-3.,40.,1.], [-40.,-37.,-44.,-42.], [4.,-3.,1.,-2.],
])
def test_distinct_midpoint_endpoint_and_multiple_graphs(theta):
    m,G=fixture()
    # Distinct midpoint and endpoint, nonuniform row normalization,
    # and both graph contributions to the trial collision derivative.
    m.linear_graphs=lambda: [(m.graph,m.M.r[2],.5),(m.graph,m.M.r[2],1.25)]
    F=np.column_stack([theta,[.25,-.5,.25,-.25]])
    F_mid=F+np.array([[-.5,.125],[.25,-.125],[-.25,.25],[.5,-.125]])
    F_end=F+np.array([[.25,-.125],[-.5,.25],[.5,-.125],[-.25,.125]])
    scales=np.array([[.5,2.],[1.,.25],[4.,.5],[2.,1.]])
    actual=approximate_jacobian(m,G,F,0,.25,scales,F_mid=F_mid,F_end=F_end)
    expected=reference_distinct(F,F_mid,F_end,.25,scales,1.75)
    assert np.isfinite(actual).all()
    np.testing.assert_allclose(actual,expected,rtol=2e-12,atol=0.)
