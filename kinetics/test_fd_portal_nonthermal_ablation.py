import json
from pathlib import Path
from unittest import TestCase

import numpy as np


class TestAblationReceipt(TestCase):
    def test_same_denominator_and_null_elastic_number_response(self):
        name='fd-portal-nonthermal-channel-ablation-2026-11-29.json'
        p=Path(__file__).parent/'results'/name
        r=json.loads(p.read_bytes())
        cases=r['cases']
        self.assertIsNone(cases['elastic']['relative_response_over_rate_squared'][0][0])
        rows=np.array([cases[k]['frozen_increment'] for k in ('both','pair','elastic')])
        finite=np.array([cases[k]['finite_increment'][0] for k in ('both','pair','elastic')])
        np.testing.assert_allclose(rows[1]+rows[2],rows[0],rtol=4e-14,atol=0)
        difference=finite-rows
        expected=difference/abs(difference[0])
        for name,values in zip(('both','pair','elastic'),expected,strict=True):
            np.testing.assert_allclose(r['signed_feedback_over_absolute_both_feedback'][name],values)
        np.testing.assert_allclose(
            r['interdependence_over_absolute_both_feedback'],expected[0]-expected[1]-expected[2],
            rtol=1e-12,atol=0)
