import json
from pathlib import Path
import unittest

import numpy as np
from one_to_two_q_first_refined_distribution_bounds import cdf_bounds, wav


class TransportBounds(unittest.TestCase):
    def test_support_envelopes_on_one_cell(self):
        a=(np.array([0.,1.]),np.array([0.,1.]),1.)
        b=(np.array([2.,3.]),np.array([0.,1.]),1.)
        self.assertEqual(cdf_bounds(1.,a),(1.,1.))
        self.assertEqual(wav(a,a),[0.,1.])
        self.assertEqual(wav(a,b),[1.,3.])

    def test_exact_endpoint_overlap_and_transport_certificate(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-refined-distribution-bounds-2026-11-29.json'
        r=json.loads(p.read_bytes())
        rows={x['q']:x for x in r['cuts']}
        self.assertEqual(rows[.001]['support_only_gap'],0.)
        self.assertGreater(rows[.003]['support_only_gap'],.0008)
        lo,hi=r['support_only_W1_bounds']
        self.assertTrue(.00025<lo<hi<.003)
