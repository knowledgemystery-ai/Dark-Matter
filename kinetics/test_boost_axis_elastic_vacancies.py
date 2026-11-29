"""Fixed-quadrature regression; no continuum or physical high-eta claim."""
import importlib
import math
import os
import unittest

from timelike_chemical_heat_eigenmodes_reference import leptons

mod = importlib.import_module(os.environ.get('ELASTIC_MODULE', 'boost_axis_elastic_heat_reference'))
# Same phase-space quadrature, directed forward-minus-reverse reference
# using expit(-logit) for both vacancies (not 1 - expit(logit)).
CASES = (
    (.85, 100., 18, False, 4.357865443398344e-41),
    (.85, 100., 25, False, 4.357819799943980e-41),
    (1.05, 100., 18, False, -1.9100690402532347e-45),
    (1.05, 100., 25, False, -1.9100537867542348e-45),
    (1., 100., 25, True, 3.2738636009841004e-44),
    (.85, -100., 25, False, 3.3241108537477846e-70),
)

class ElasticVacancies(unittest.TestCase):
    def test_fixed_node_rates(self):
        for r, eta, n, linear, want in CASES:
            with self.subTest(r=r, eta=eta, n=n):
                q = mod.integrate(.15, .15*r, eta, leptons[0], n=n, linear=linear)
                self.assertTrue(math.isclose(q, want, rel_tol=2e-12, abs_tol=0))
                if not linear:
                    self.assertGreater(q*(1/(.15*r)-1/.15), 0)

    def test_directed_moments(self):
        for r, eta, n, linear, want in CASES:
            if linear:
                continue
            with self.subTest(r=r, eta=eta, n=n):
                q, moments = mod.integrate(.15, .15*r, eta, leptons[0], n=n, return_event_moments=True)
                self.assertTrue(math.isclose(q, want, rel_tol=2e-12, abs_tol=0))
                self.assertTrue(math.isclose(moments[1], want, rel_tol=2e-12, abs_tol=0))
                self.assertGreater(moments[0], 0)
                self.assertGreater(moments[2], 0)
                self.assertLessEqual(abs(moments[1]), math.sqrt(moments[0])*math.sqrt(moments[2]))

    def test_eta_tangent(self):
        for r in (.85, 1.05):
            with self.subTest(r=r):
                q, t = mod.integrate(.15, .15*r, 100., leptons[0], n=25, return_eta_tangent=True)
                h=1e-4
                up=mod.integrate(.15, .15*r, 100.+h, leptons[0], n=25)
                dn=mod.integrate(.15, .15*r, 100.-h, leptons[0], n=25)
                self.assertNotEqual(t, 0)
                self.assertTrue(math.isclose(t,(up-dn)/(2*h),rel_tol=1e-7,abs_tol=0))
                self.assertTrue(math.isclose(t, -q, rel_tol=1e-12,abs_tol=0))

if __name__ == '__main__':
    unittest.main()
