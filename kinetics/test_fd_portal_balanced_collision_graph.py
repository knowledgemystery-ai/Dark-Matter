from unittest import TestCase

import numpy as np
from scipy.special import expit

from fd_portal_balanced_collision_graph import graph
from fd_portal_fixed_chart_pair_feedback import value
from fd_portal_time_balanced_pair_elastic import elastic_polynomial


class TestCollisionGraph(TestCase):
    def test_held_graph_and_independent_derivatives(self):
        p=np.array([.12,.18,.33,.45])
        T=.13
        M=np.array([[.1,.4,0,0],[.4,.2,.3,0],[0,.3,.4,.5],[0,0,.5,.6]])
        X=np.exp((p[:,None]+p[None,:])/(2*T))
        F,R=M/X,M*X
        G=M*np.exp((p[:,None]-p[None,:])/(2*T))
        f=expit(-p/T); V=np.array([1.1,.3,.4,.9])
        A,B,W,P,_=graph(F,R,G,f)
        z=np.array([.2,-.7,1.,.31]); d=(z*f*(1-f))[None,:]
        ja=elastic_polynomial(G,f,V,d)[1][0]*V
        jb=value(np.stack((F,R)),f,V,d)[1][0]*V
        np.testing.assert_allclose(ja,-A@z,rtol=1e-14,atol=1e-16)
        np.testing.assert_allclose(jb,-B@z,rtol=1e-14,atol=1e-16)
        self.assertLess(np.max(abs(A@np.ones_like(z))),1e-16)
        self.assertGreater(np.min(np.linalg.eigvalsh(A+B)),0.)
        q=((z[:,None]-z[None,:])**2*W+(z[:,None]+z[None,:])**2*P).sum()/2
        np.testing.assert_allclose(q,-z@(ja+jb),rtol=2e-14)
