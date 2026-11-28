import json
from pathlib import Path
import unittest

from early_pole_native_cold_own_neutral_budget import DATE,run


class NumberNeutralEnergy(unittest.TestCase):
    def test_exact_signed_bands_and_separate_root_scales(self):
        p=Path(__file__).resolve().parent/'results'
        R=run(p)
        self.assertEqual(R,json.loads((p/f'early-pole-native-cold-own-neutral-budget-{DATE}.json').read_bytes()))
        for mesh in R['by_mesh']:
            for b in mesh:
                n,e,x=b['roots_number_total_centered']
                self.assertTrue(n<e<x)
                self.assertLess(b['centered_net'],0.)
                self.assertLess(abs(b['total_number_residual']),1.2e-31)
                self.assertGreater(b['by_band_number'][0],0.)
                self.assertTrue(all(v<0 for v in b['by_band_number'][1:]))
                self.assertTrue(all(.59<j<.61 for j in b['between_fraction_slope_symmetric']))
                self.assertTrue(5e-8<b['relative_number_to_total_shift']<8e-8)
                self.assertTrue(.005<b['relative_number_to_centered_shift']<.0072)
                self.assertLess(b['decomposition_absolute_error'],3.3e-39)
            self.assertLess(mesh[1]['roots_number_total_centered'][2],mesh[0]['roots_number_total_centered'][0])
