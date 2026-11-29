"""Check positive event windows, spectral transfers and fixed receipt provenance."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_redshift_first_order_pair_source import windows
from fd_portal_redshift_first_order_spectrum import run

DATA=Path(__file__).parent/'results'


class PortalFirstOrderSpectrum(unittest.TestCase):
    def test_smooth_positive_partition(self):
        w=windows(np.r_[0.,np.geomspace(1e-14,1e4,500)])
        self.assertTrue(np.all(w>=0.))
        np.testing.assert_allclose(w.sum(axis=1),1.,rtol=0.,atol=4e-15)

    def test_number_redistribution_and_energy(self):
        a=DATA/'fd-portal-redshift-first-order-pair-source-2026-11-29.json'
        b=DATA/'fd-portal-redshift-first-order-elastic-source-2026-11-29.json'
        c=DATA/'fd-portal-redshift-first-order-spectrum-2026-11-29.json'
        d=run(a,b)
        self.assertEqual(d,json.loads(c.read_bytes()))
        net=np.asarray(d['total_projected_per_original_count'])
        self.assertLess(net[0,0],0.)
        self.assertGreater(net[:,0].sum(),0.)
        self.assertAlmostEqual(float(np.sum(np.array(d['signed_elastic_contribution'])[:,0])),0.,places=13)
        self.assertGreater(d['fractional_kinetic_above_smooth_q8'],.008)
        self.assertLess(d['max_l1_number_measure_perturbation_per_carried_count'],.0012)

    def test_reject_wrong_projection(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'wrong'
            p.write_bytes(b'not the expected receipt')
            with self.assertRaisesRegex(ValueError,'exact positive pair'):
                run(p,p)
