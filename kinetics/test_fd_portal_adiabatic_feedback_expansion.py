"""Verify panel integration and the finite feedback receipts."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
from hashlib import sha256

from fd_portal_adiabatic_feedback_expansion import local_integral_nodes, run
from fd_portal_adiabatic_feedback_half_strength import COEFF

DATA = Path(__file__).parent / 'results'


class PortalAdiabaticFeedback(unittest.TestCase):
    def test_local_polynomial_integrals(self):
        for n in (4,7):
            nodes,w,B = local_integral_nodes(n)
            for k in range(n):
                got = B@nodes**k
                exact = (nodes**(k+1)-(-1)**(k+1))/(k+1)
                np.testing.assert_allclose(got,exact,rtol=0.,atol=2e-14)
                self.assertAlmostEqual(float(w@nodes**k),(1-(-1)**(k+1))/(k+1),places=13)

    def test_reference_admission(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'not a pinned input'
            p.write_bytes(b'different reference')
            with self.assertRaisesRegex(ValueError,'exact collision-off'):
                run(p,p)

    def test_resolved_second_order_feedback(self):
        j=json.loads((DATA/'fd-portal-adiabatic-feedback-expansion-2026-11-29.json').read_bytes())
        self.assertLess(j['comparison_defect'],2e-7)
        for r in j['rules']:
            self.assertLess(r['step_difference'],1e-8)
            for e1,e2,q1,q2 in zip(r['first_error'],r['second_error'],r['first'],r['second'],strict=True):
                self.assertLess(e2,.03*e1)
                self.assertGreater(q1,0.)
                self.assertLess(q2,0.)


    def test_direct_half_strength_remainder(self):
        x = DATA/'fd-portal-adiabatic-feedback-expansion-2026-11-29.json'
        b = DATA/'fd-portal-adiabatic-feedback-half-strength-2026-11-29.json'
        j = json.loads(b.read_bytes())
        self.assertEqual(sha256(x.read_bytes()).hexdigest(),COEFF)
        self.assertEqual(j['coefficient_sha256'],COEFF)
        self.assertLess(max(j['ledgers']),2e-7)
        for e,r in zip(j['half_error'],j['error_contraction_from_full'],strict=True):
            self.assertLess(e,3e-7)
            self.assertGreater(r,7.5)
            self.assertLess(r,8.5)
