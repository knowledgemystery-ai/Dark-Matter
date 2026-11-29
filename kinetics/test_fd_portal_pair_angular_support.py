from unittest import TestCase

import numpy as np

from fd_portal_pair_projection_probe import event_arrays
from positive_fd_portal_quadrature_reference import PositivePortal


class TestDarkAngularCap(TestCase):
    def test_exact_unblocked_flat_integral_and_visible_reciprocity(self):
        T,D,ceiling=.047,.03,.097
        p=PositivePortal((9,14,16),75.)
        for spin in (True,False):
            args=dict(spin_l2=spin)
            ea,eb,F,R=event_arrays(p,T,D,energy_ceiling=ceiling,**args)
            nonzero=R>1e-200
            self.assertTrue(np.all(eb[nonzero]<=ceiling))
            np.testing.assert_allclose(F[nonzero],(R*np.exp(-(ea+eb)/T))[nonzero],rtol=2e-13,atol=1e-280)
        M,Q,k,W,v=p.geometry(T)
        cap=np.clip((2*ceiling-Q)/(k*np.sqrt(v)[:,None]),0.,1.)
        self.assertTrue(np.any((cap>0)&(cap<1)))
        self.assertTrue(np.any(cap==0))
        *_,F,R=event_arrays(p,T,D,spin_l2=False)
        *_,Fc,Rc=event_arrays(p,T,D,spin_l2=False,energy_ceiling=ceiling)
        for old,new in ((F,Fc),(R,Rc)):
            a,b=[x.reshape(*Q.shape,16).sum(axis=-1) for x in (old,new)]
            np.testing.assert_allclose(b,a*cap,rtol=7e-14,atol=1e-290)

    def test_partial_interval_legendre_primitive(self):
        from scipy.special import expit
        from fd_portal_pair_projection_probe import leptons, rule
        T,D,ceiling=.045,.029,.105
        p=PositivePortal((8,13,18),75.)
        M,Q,k,W,v=p.geometry(T)
        cap=np.clip((2*ceiling-Q)/(k*np.sqrt(v)[:,None]),0.,1.)
        z,w=rule(18)
        z,w=(z+1.)/2,w/2
        p2w=w*(3*z*z-1.)/2.
        *_,records=event_arrays(p,T,D,by_flavor=True,energy_ceiling=ceiling)
        for i,m in enumerate(leptons):
            ok=M>2*m
            vf=1-(2*m/M[ok])**2
            sp=(2/3)*v[ok]*vf/(3-v[ok]-vf+v[ok]*vf/3)
            o=k[ok,:,None]*np.sqrt(vf)[:,None,None]*z/2.
            u=Q[ok,:,None]/2.
            visible=expit((u-o)/T)*expit((u+o)/T)
            c=cap[ok]
            amp=(1+2*(m/M[ok])**2)*np.sqrt(vf)
            expected=W[ok]*amp[:,None]*((visible@w)*c+(sp[:,None]*(visible@p2w))*(c**3-c)/2.)
            got=records[i,1].reshape(*Q.shape,18)[ok].sum(axis=-1)
            np.testing.assert_allclose(got,expected,rtol=2e-13,atol=1e-290)
