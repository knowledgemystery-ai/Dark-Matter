"""Endpoint fractions and Pauli-selected rare arms: exact binary64-input oracle."""
from fractions import Fraction as Q
import unittest
import numpy as np
from fd_portal_pair_projection_core import (
    project, deposit, factorized_parent_defect, convex_step_coefficients,
)


def exact_weights(a, b, x):
    a, b, x = map(lambda y: Q(float(y)), (a, b, x))
    return (b-x)/(b-a), (x-a)/(b-a)


class TestProjectionEndpoint(unittest.TestCase):
    def test_endpoint_weights_exact_rational(self):
        for scale in (1e-100, 1e-10, 1., 1e10, 1e100):
            for lo, hi in ((.2, 1.), (.1, 1.1), (.1234, 1.457), (0., 2.)):
                a, b = lo*scale, hi*scale
                for x in (a, np.nextafter(a, b), a+(b-a)*.25,
                          a+(b-a)*.5, np.nextafter(b, a), b):
                    exact = np.array(exact_weights(a, b, x), float)
                    with self.subTest(a=a, b=b, x=x):
                        keep, (i, j), weights = project(np.array([x]), [a,b])
                        self.assertTrue(keep[0])
                        self.assertEqual((i[0], j[0]), (0,1))
                        np.testing.assert_allclose(np.array(weights)[:,0], exact,
                                                   rtol=4e-15, atol=0.)
                        self.assertLessEqual(abs(weights[0][0]+weights[1][0]-1), 4e-16)

    def test_pauli_selected_two_rare_arms(self):
        for a,b in ((.2,1.), (.1,1.1), (.1234,1.457), (0.,2.)):
            x = np.nextafter(b,a)
            y = np.nextafter(x,a)
            qa, qx, qy = map(lambda v: Q(float(v)), (a,x,y))
            for energy in (x,y):
                qy = Q(float(energy))
                wx = exact_weights(a,b,x)[0]
                wy = exact_weights(a,b,energy)[0]
                rate = wx*wy
                grid = rate*2*qa
                parent = rate*(qx+qy)
                defect = grid-parent
                for direction in (0,1):
                    f = np.array([0.,1.] if direction == 0 else [1.,0.])
                    u,d = ([1.],[0.]) if direction == 0 else ([0.],[1.])
                    args = (f, [a,b], [x], [energy], u, d)
                    with self.subTest(a=a,b=b,y=energy,direction=direction):
                        got = deposit(*args)
                        np.testing.assert_allclose(got[direction], [float(2*rate),0.], rtol=4e-15,atol=0.)
                        for k, value in ((2,grid),(4,parent),(5,-defect)):
                            self.assertAlmostEqual(got[k][1-direction],0.)
                            np.testing.assert_allclose(got[k][direction],float(value),rtol=4e-15,atol=0.)
                        fast,bound = factorized_parent_defect(*args)
                        np.testing.assert_allclose(fast[direction],float(defect),rtol=4e-15,atol=0.)
                        np.testing.assert_allclose(bound[direction],float(-defect),rtol=4e-15,atol=0.)
                        A,B = convex_step_coefficients(*args,[1.,1.])
                        observed = (1-f)*A if direction == 0 else f*B
                        np.testing.assert_allclose(observed,got[direction],rtol=4e-15,atol=0.)

    def test_excluded_extreme_energies_no_extrapolation(self):
        with np.errstate(over='raise', invalid='raise', divide='raise', under='ignore'):
            ok, _, (wl,wr) = project([0.,1e-200,1e308], [1e-200,2e-200])
        np.testing.assert_array_equal(ok, [False,True,False])
        np.testing.assert_array_equal(wl, [1.,1.,0.])
        np.testing.assert_array_equal(wr, [0.,0.,1.])


if __name__ == '__main__':
    unittest.main()
