"""Distinguish the two-integration check from assumptions about the physical yield."""
import json
from pathlib import Path
import unittest

import numpy as np

from one_to_two_q_first_continuum_frozen_clock import AGES, distribution
from scipy.special import roots_legendre


class FrozenClock(unittest.TestCase):
    def test_empty_clock_and_positive_spontaneous_source(self):
        a=distribution(np.array([.00086,.004,1.]),roots_legendre(64))
        self.assertEqual(a.shape,(2*len(AGES)+1,3))
        self.assertTrue((a[0]==0).all() and (a[len(AGES)]==0).all())
        self.assertTrue((a[-1]>0).all() and (a[1:len(AGES)]>0).all())

    def test_exact_frozen_run_is_reproduced(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-continuum-frozen-clock-2026-11-29.json'
        d=json.loads(p.read_bytes())
        self.assertLess(d['independent_error_max'],2e-7)
        self.assertAlmostEqual(d['cold_initial_source']/d['cold_source_reference'],1.)
        self.assertGreater(d['clocks'][-1]['cold_q003_share'],.999)
        self.assertGreater(d['clocks'][-1]['generated_T3']/d['clocks'][1]['generated_T3'],1000)
