"""Scoped FD/BE inverse-flow and vacancy regression controls, not an EOS test."""
import unittest
import numpy as np
from scipy.special import expit
from three_species_decay_onsager_reference import flow, events, vectors, mp


class DecayFlowTests(unittest.TestCase):
    def test_directed_weights(self):
        E = np.array([[.1, .052, .048]])
        Ts = np.full(3, .1)
        # Direct 100-digit FD/BE gain minus loss on the represented affinities.
        rows = [
            ([1000., .52, .48], -.6052065016167708),
            ([750., .52, .48], -.6052065016167708),
            ([.2, -42., 50.], 2.587178962841221e-19),
            ([-50., -48., .1], 1.3142177877925069e-20),
            ([1., .5, .5], 0.),
            ([.7, 1.4, .5], .4727286436921644),
            ([3., .4, .7], -.3206923096032083),
            ([-40., -.2, .1], 4.73049378649298),
            ([725., .3, .4], -.8652625320144788),
        ]
        for x, expected in rows:
            with self.subTest(x=x), np.errstate(over='raise', invalid='raise'):
                eta = E[0]/Ts - np.array(x)
                F, S = flow(E, np.ones(1), .1, eta, Ts)
                np.testing.assert_allclose(F, expected*vectors(E, .1)[0],
                                           rtol=1e-12, atol=1e-30)
                self.assertTrue(np.isfinite(S) and S >= 0.)

    def test_actual_event_nodes(self):
        E, W = events(.1)
        idx = np.linspace(0, len(E)-1, 128, dtype=int)
        E, W = E[idx], W[idx]
        # Cold parent, hot daughters; finite inverse flow on actual model nodes.
        F, S = flow(E, W, .1, [0., 0., 0.], [.0001, .1, .1])
        np.testing.assert_allclose(S, 5.7364130364660365e-11, rtol=1e-12)
        self.assertTrue(np.all(np.isfinite(F)))
        self.assertLess(F[2], 0.)
        self.assertAlmostEqual(F[0]+F[2], 0., delta=1e-24)
        self.assertAlmostEqual(F[0]+F[4], 0., delta=1e-24)
        self.assertAlmostEqual(F[1]+F[3]+F[5], 0., delta=1e-24)

    def test_archived_local_linear_controls(self):
        for T in (.010, .014, .020, .04, .1, .3, .6882487043, .95):
            with self.subTest(T=T):
                E, W = events(T)
                v = vectors(E, T)
                G = expit(-E[:,0]/T)*expit(E[:,1]/T)/(-np.expm1(-E[:,2]/T))
                F = (v.T*(W*G))@v
                d = np.array([.4,.7,-.6,.2,-.03,-.55])*min(3e-6, mp/T)
                f0, p0 = flow(E, W, T, d[::2], T*np.exp(d[1::2]))
                f1, p1 = flow(E, W, T, -d[::2], T*np.exp(-d[1::2]))
                err = np.linalg.norm((f0-f1)/2+F@d)/np.linalg.norm(F@d)
                self.assertLess(err, 8e-7)  # original gate, unchanged
                self.assertGreaterEqual(p0, 0.)
                self.assertGreaterEqual(p1, 0.)


if __name__ == '__main__':
    unittest.main()
