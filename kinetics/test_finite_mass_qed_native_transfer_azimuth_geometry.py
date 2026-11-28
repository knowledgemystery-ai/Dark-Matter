from pathlib import Path
import unittest

import numpy as np

from finite_mass_qed_native_transfer_azimuth_geometry import run
from finite_mass_qed_native_transfer_azimuth_interpolation import event

R=Path(__file__).parent/'results'


class TestAzimuth(unittest.TestCase):
    def test_geometry_both_signs(self):
        for p in (2,227):
            a=run(R,p)
            self.assertGreater(min(a['analytic_real_axis_denominator_margins']),0.)
            self.assertGreater(a['medium_supported_radial_cosine_nodes'],0)
            self.assertLess(a['maximum_direct_harmonic_identity_defect'],3e-12)
            self.assertTrue(0<a['second_propagator']['max_amplitude_over_center']<1)

    @unittest.skipUnless(np.finfo(np.longdouble).eps<np.finfo(np.float64).eps/16,
                         'requires actual extended precision')
    def test_heldout_expanded_precision(self):
        a=run(R,2)['first_propagator']
        b=event(R,2,a['cosine_at_worst_grid_node'],a['parent_energy_at_worst_grid_node'])
        self.assertTrue(b['extended']['passes_3e_minus_12'])
        self.assertLess(b['extended']['heldout_max_point_defect'],5e-13)
        self.assertLess(b['extended']['max_average_defect'],5e-13)


if __name__=='__main__':
    unittest.main()
