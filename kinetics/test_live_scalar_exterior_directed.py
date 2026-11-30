"""Directed FD/BE weight and reciprocal ledger checks on a manufactured chart."""
from decimal import Decimal, localcontext
from types import SimpleNamespace
import math

import numpy as np
import pytest

from early_pole_joined_scalar_exterior_source_reference import band_kernel
from early_pole_decay_mode_clock_reference import G, KAPPA


class Cell:
    ec, de, m = .3, .1, 0.
    def basis(self,p):
        return (p-self.ec)/self.de
    def pfrombare(self,e):
        return e


C=SimpleNamespace(M=SimpleNamespace(r=(None,slice(0,1),slice(1,2)),cells=[Cell(),Cell()]))
Q=.025
# Parent and daughter represented energies are p+q and p.  This is a
# manufactured chart with positive support, not a production pole solution.
E=np.array([[.325,.1],[.3,.1]])
SCALE=G*KAPPA*.05*(1.06*.05)**2/(Q*Q)
GEOMETRY=(.2-Q*math.log((.4+Q)/(.2+Q)))*SCALE


def exact(a,b,fs):
    # 800 digits: retain FD vacancies even at logits 750 and distinguish
    # tiny affinities when fs is 1e300.  Decimal.from_float pins the inputs.
    with localcontext() as ctx:
        ctx.prec=800
        a,b,f=map(Decimal.from_float,(float(a),float(b),float(fs)))
        fp=1/(1+(-a).exp()); fd=1/(1+(-b).exp())
        gain=fp*(1-fd)*(1+f); loss=fd*(1-fp)*f
        net=gain-loss
        aff=a-b+((1+f)/f).ln() if f else None
        return [float(gain),float(loss),float(net),float(net*Decimal.from_float(Q)),float(net*aff) if f else None]


CASES=[
    (0.,0.,0.),(.3,-.4,.2),(-.4,.3,2.),(-3.,2.,.5),
    (40.,40.,0.),(40.,40.,1.),(40.,41.,2.),(41.,40.,2.),
    (80.,80.,1.),(80.,81.,2.),(100.,99.,.125),
    (750.,750.,1e300),(749.,750.,1e300),(-750.,-749.,1e300),
    (0.,0.,1e20),(0.,0.,1e300),(40.,40.,1e100),
    (-.3,.5,1e-320),(40.,41.,1e-320),
    (0.,0.,np.nextafter(0.,1.)),(-40.,-40.,1.),
    (.5,1.5,1/(math.e-1)+1e-8),(.5,1.5,1/(math.e-1)-1e-8),
]


@pytest.mark.parametrize('a,b,fs',CASES)
def test_directed_ledger(a,b,fs):
    F=np.array([[a,0.],[b,0.]])
    expected=exact(a,b,fs)
    if fs==0.:
        out=band_kernel(C,E,F,Q,0.,fs,radial_order=20)
    else:
        out,dy,entropy=band_kernel(C,E,F,Q,0.,fs,radial_order=20,ledger=True)
        # Reciprocal number and scalar energy use the very same signed flux.
        np.testing.assert_allclose(dy[:,0]/GEOMETRY,[-expected[2],expected[2]],rtol=2e-8,atol=1e-315)
        np.testing.assert_allclose(entropy/GEOMETRY,expected[4],rtol=2e-8,atol=1e-315)
        assert entropy>=0.
    np.testing.assert_allclose(out/GEOMETRY,expected[:4],rtol=2e-8,atol=1e-315)


@pytest.mark.parametrize('fs',[-1.,np.nan,np.inf])
def test_invalid_scalar_occupation(fs):
    with pytest.raises(ValueError):
        band_kernel(C,E,np.zeros((2,2)),Q,0.,fs)
