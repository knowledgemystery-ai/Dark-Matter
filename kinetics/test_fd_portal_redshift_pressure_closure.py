"""Validate physical moment matching and distinct held-out predictions."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_redshift_pressure_closure import INPUTS,run

DATA=Path(__file__).parent/'results'


class PortalPressureClosure(unittest.TestCase):
    def test_equal_constraints_and_distinct_held_moments(self):
        r=json.loads((DATA/'fd-portal-redshift-pressure-closure-2026-11-29.json').read_bytes())
        self.assertEqual(r['inputs'],list(INPUTS))
        self.assertLess(r['maximum_rule_difference'],2e-11)
        for x in r['rules']:
            np.testing.assert_allclose(x['physical_increments'],r['physical_exact_increments'],rtol=0.,atol=2e-11)
            self.assertGreater(x['pressure_fit_tail_kinetic'],r['speed_fit_tail_kinetic'])
            self.assertLess(x['pressure_fit_tail_kinetic'],r['exact_tail_kinetic'])
            self.assertLess(x['pressure_fit_speed_numerator'],r['exact_speed_numerator'])
            self.assertGreater(x['speed_fit_pressure'],r['physical_exact_increments'][2])

    def test_exact_inputs_required(self):
        with TemporaryDirectory() as d:
            p=Path(d)/'wrong';p.write_bytes(b'unpinned')
            with self.assertRaisesRegex(ValueError,'exact signed source'):
                run(p,p,p,p)

    def test_direct_event_pressure_bound_and_no_elastic_number_creation(self):
        pair=json.loads((DATA/'fd-portal-redshift-pair-pressure-projection-2026-11-29.json').read_bytes())
        elastic=json.loads((DATA/'fd-portal-redshift-elastic-pressure-projection-2026-11-29.json').read_bytes())
        v=np.array(pair['rates_per_original_dark_count'])
        self.assertTrue(np.all(v[:,:,3]>=0.))
        self.assertTrue(np.all(v[:,:,3]<=(2./3)*v[:,:,1]))
        self.assertAlmostEqual(sum(z[0] for z in elastic['spectrum_net_per_original_count']),0.,places=13)

    def test_mutually_exclusive_moments(self):
        from fd_portal_redshift_first_order_pair_source import run as pair
        d=Path('unused')
        with self.assertRaisesRegex(ValueError,'one additional event moment'):
            pair(d,d,speed=True,pressure=True)
