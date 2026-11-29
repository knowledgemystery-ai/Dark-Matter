import json
from pathlib import Path
from unittest import TestCase

import numpy as np


class TestKernelQuadratureReceipt(TestCase):
    def test_independent_and_joint_contrasts_reconstruct(self):
        filename="fd-portal-nonthermal-kernel-quadrature-2026-11-29.json"
        with (Path(__file__).parent/"results"/filename).open() as f:
            receipt=json.load(f)
        expected={"fine":([21,52,40],28),"pair-only":([25,60,48],28),
                  "elastic-only":([21,52,40],36),"combined":([25,60,48],36)}
        cases=receipt["cases"]
        self.assertEqual(set(cases),set(expected))
        for name,c in cases.items():
            self.assertEqual((c["pair_orders"],c["elastic_order"]),expected[name])
            self.assertEqual((c["q_max"],c["radial"],c["segments"]),(64.,512,32))
            self.assertEqual(c["multipliers"],[1])
        keys=("frozen_increment","finite_increment","relative_response_over_rate_squared")
        for key in keys:
            b,p,e,c=(np.asarray(cases[n][key]).reshape(-1) for n in expected)
            for name,change in zip(("pair-only","elastic-only","combined"),(p-b,e-b,c-b),strict=True):
                np.testing.assert_allclose(
                    receipt["signed_changes_over_absolute_fine_value"][name][key],
                    change/abs(b),atol=1e-15,rtol=2e-12)
            np.testing.assert_allclose(
                receipt["interaction_over_absolute_fine_value"][key],
                (c-p-e+b)/abs(b),atol=1e-15,rtol=2e-12)
