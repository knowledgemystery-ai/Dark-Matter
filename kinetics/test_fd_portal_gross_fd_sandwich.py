"""Regression for the two-sided energy/number inequality and conditional sign."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_gross_fd_sandwich import PIN, box_sign, run

DATA = Path(__file__).parent / 'results'


class PortalGrossFDSandwich(unittest.TestCase):
    def test_exact_reference_admission(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'other'
            p.write_bytes(b'not accepted')
            with self.assertRaisesRegex(ValueError,'exact accepted'):
                run(p,p)

    def test_analytic_box_and_held_charts(self):
        p=DATA/'fd-portal-gross-fd-sandwich-2026-11-29.json'
        j=json.loads(p.read_bytes())
        self.assertEqual(j['prior_sha256'],PIN)
        self.assertEqual([len(j[k]) for k in ('accepted_live','collision_off_chart')],[13,33])
        for row in j['accepted_live']+j['collision_off_chart']:
            lo,x,hi=map(np.asarray,(row['lower'],row['exact'],row['upper']))
            self.assertTrue(np.all(lo<=x))
            self.assertTrue(np.all(x<=hi))
            self.assertLess(row['quadrature_error'],3e-8)
            self.assertTrue(row['proves_total_heat_into_dark'])
            self.assertGreater(min(row['uniform_parameter_box']['margin_over_monotone_forward_upper']),0.)
        last=j['collision_off_chart'][-1]
        self.assertGreater(last['threshold_affinity'],0.)
        self.assertTrue(all(last['proves_timelike_forward']))

    def test_box_checker_refuses_a_large_uncertainty(self):
        with self.assertRaisesRegex(ArithmeticError,'not certified'):
            box_sign(.1455,.1109,-.069,eta_radius=1.)
