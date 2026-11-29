"""Manufactured partly clipped on-shell cells; no physical solver claim."""
import numpy as np
import pytest
from scipy.special import roots_legendre, expit
from massive_fv_fixed_bath_reference import integrated_area


def constants(M,m,b):
    # Independent invariant discriminant (ordinary finite test domain).
    K=(M*M-m*m-b*b)/2
    return K,np.sqrt(K*K-m*m*b*b)


def reverse_reference(e,r,M,m,b,order):
    """Fermion-energy outer chart; rapidity removes threshold singularity."""
    K,D=constants(M,m,b)
    z,w=roots_legendre(order)
    t,w=(z+1)/2,w/2
    breaks=[float(r[0]),float(r[1])]
    for q in e:
        mid=K*q/m**2
        span=D*np.sqrt((q-m)*(q+m))/m**2
        breaks.extend(float(np.clip(v,*r)) for v in (mid-span,mid+span))
    breaks=sorted(set(breaks))
    out=np.zeros(5)
    for lo,hi in zip(breaks,breaks[1:]):
        low,high=np.arccosh(np.array([lo,hi])/b)
        eta=low+(high-low)*t
        rr=b*np.cosh(eta)
        center=K*rr/b**2
        span=D*b*np.sinh(eta)/b**2
        l=np.maximum(e[0],center-span)
        h=np.maximum(l,np.minimum(e[1],center+span))
        q=l[:,None]+(h-l)[:,None]*t
        r2=rr[:,None]
        W=w[:,None]*w*(high-low)*b*np.sinh(eta[:,None])*(h-l)[:,None]
        fd=expit(-q-r2)
        out+=np.array([np.sum(W*fd),np.sum(W*fd*q),np.sum(W*fd*r2),
                       np.sum(W*q),np.sum(W*r2)])
    return out


def threshold_case(M,m,b,rel,frac):
    K,D=constants(M,m,b)
    e=np.array([m,m*(1+rel)])
    center=K/m
    high=(K*e[1]+D*np.sqrt((e[1]-m)*(e[1]+m)))/m**2
    r=np.array([center+frac*(high-center),high+0.1*(high-center)])
    return e,r


@pytest.mark.parametrize('M,m,b',[(1.,.2,.3),(.1,.008,.018),(.005,.0004,.0009)])
@pytest.mark.parametrize('rel',[1e-2,1e-4])
@pytest.mark.parametrize('frac',[.25,0.,-.25])
def test_cut_cell_moments_near_boson_rest(M,m,b,rel,frac):
    e,r=threshold_case(M,m,b,rel,frac)
    ref=reverse_reference(e,r,M,m,b,256)
    coarse=reverse_reference(e,r,M,m,b,128)
    assert np.all(ref>0)
    np.testing.assert_allclose(coarse,ref,rtol=5e-9,atol=0)
    got=np.asarray(integrated_area(e,r,M,m,b,12)).ravel()
    np.testing.assert_allclose(got,ref,rtol=1e-8,atol=0)


def test_no_support_is_exact_zero():
    got=integrated_area(np.array([.2,.2001]),np.array([.3,.31]),1.,.2,.3,12)
    assert np.array_equal(np.asarray(got),np.zeros((5,1,1)))


def test_cut_cell_additivity():
    e,r=threshold_case(1.,.2,.3,1e-2,0.)
    split=np.array([e[0],e.mean(),e[-1]])
    full=np.asarray(integrated_area(e,r,1.,.2,.3,12)).ravel()
    divided=np.asarray(integrated_area(split,r,1.,.2,.3,12)).sum((1,2))
    np.testing.assert_allclose(full,divided,rtol=1e-8,atol=0)
