from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_pair_spin_frozen_audit import spin_removed, mchi, PositivePortal
from fd_portal_pair_projection_probe import event_arrays


class TestFrozenSpinProjection(TestCase):
    def test_factorized_signed_channels_match_explicit_event_subtraction(self):
        T,D,D0,eta,x,endpoint=.035,.027,.030,-.4,.4,1.58
        portal=PositivePortal((9,14,16), tail=70.)
        a,b,_,_,base=event_arrays(portal,T,D,by_flavor=True)
        *_,flat=event_arrays(portal,T,D,by_flavor=True,spin_l2=False)

        def q(e):
            return np.sqrt(np.maximum((e-mchi)*(e+mchi),0.))*np.exp(x)/D0

        def obs(q):
            p=D0*q*np.exp(-endpoint)
            K=p*p/(np.hypot(mchi,p)+mchi)
            return np.array([np.ones(q.shape),K,K*expit(np.log(np.maximum(q,1e-200)/32)/.18)])

        qa,qb=q(a),q(b)
        A=expit(eta-np.hypot(mchi,D0*qa)/D0)
        B=expit(eta-np.hypot(mchi,D0*qb)/D0)
        weight=obs(qa)+obs(qb)
        keep=(qa<=64.)&(qb<=64.)
        direct=(flat-base)*np.array([(1-A)*(1-B),-A*B])[None,:,:]*keep
        direct=direct@weight.T
        factored=spin_removed(T,D,x,endpoint,D0,eta,portal)
        rel_scale=np.maximum(np.max(abs(direct),axis=1,keepdims=True),1e-200)
        self.assertGreater(abs(direct[0,0,-1]),1e-38)
        self.assertLess(np.max(abs((factored-direct)/rel_scale)),3e-10)
