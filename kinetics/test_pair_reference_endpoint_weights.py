"""Exact represented-float controls for the three pair-reference callers."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
import unittest
import numpy as np
from pair_projection_reference import bracket_energy, deposit
from pair_boundary_moments_reference import project_with_edge_moments
from equilibrium_reconstruction_reference import reconstruct


def weights(a,b,x):
    a,b,x=map(lambda y: Q(float(y)), (a,b,x))
    return (b-x)/(b-a), (x-a)/(b-a)


def occupation(a,b,x,h,stat):
    wl,wr=weights(a,b,x)
    affinity=wl*Q(float(h[0]))+wr*Q(float(h[1]))
    with localcontext() as ctx:
        ctx.prec=100
        z=Decimal(affinity.numerator)/Decimal(affinity.denominator)
        return float(1/((-z).exp()-1) if stat=='BE' else 1/(1+(-z).exp()))


class TestReferenceEndpoint(unittest.TestCase):
    def test_positive_deposit_and_signed_edge_ledger(self):
        for scale in (1e-80,1.,1e80):
            for lo,hi in ((.2,1.),(.1,1.1),(.1234,1.457)):
                a,b=lo*scale,hi*scale
                x=np.nextafter(b,a)
                for _ in range(3):
                    ref=np.array(weights(a,b,x),float)
                    with self.subTest(a=a,b=b,x=x):
                        np.testing.assert_allclose(deposit([x],[a,b]),ref,rtol=4e-15,atol=0)
                        for signed in (-2.,3.):
                            cnt,edge=project_with_edge_moments([x],[signed],[a,b],[0.,2*b])
                            np.testing.assert_allclose(cnt,signed*ref,rtol=4e-15,atol=0)
                            np.testing.assert_array_equal(edge,0.)
                    x=np.nextafter(x,a)

    def test_affinity_reconstruction_near_upper_endpoint(self):
        for a,b in ((.2,1.),(.1,1.1),(.1234,1.457)):
            x=np.nextafter(b,a)
            for _ in range(3):
                for h,stat in (([-1.,-1e-16],'BE'),([1e16,-1.],'FD')):
                    expect=occupation(a,b,x,h,stat)
                    with self.subTest(a=a,b=b,x=x,stat=stat):
                        got=reconstruct([x],[a,b],h,stat)[0]
                        np.testing.assert_allclose(got,expect,rtol=4e-15,atol=0)
                x=np.nextafter(x,a)

    def test_compatibility_bracket_and_support(self):
        i,j,w=bracket_energy([.2,.4,1.],[.2,.6,1.])
        np.testing.assert_array_equal(i,[0,0,1])
        np.testing.assert_array_equal(j,[1,1,2])
        np.testing.assert_allclose(w,[0.,.5,1.],rtol=4e-15,atol=0)
        for x in ([.1],[1.01]):
            with self.assertRaises(ValueError):
                bracket_energy(x,[.2,1.])
        np.testing.assert_array_equal(deposit([],[.2,1.]),[0.,0.])

    def test_nonphysical_mean_rejected(self):
        with self.assertRaises(ValueError):
            deposit([.5],[-1.,1.])


if __name__=='__main__':
    unittest.main()
