import json
from pathlib import Path
import unittest


class PortalCalibrationSensitivity(unittest.TestCase):
    def test_good_fixed_design_does_not_guarantee_unbiased_weights(self):
        p=Path(__file__).parent/'results'/'fd-portal-flavor-temperature-calibration-2026-11-29.json'
        r=json.loads(p.read_bytes())
        for a in r['tested']:
            self.assertLess(a['condition'],1.5)
            self.assertTrue(all(abs(u-v)<1e-12 for u,v in zip(a['unbiased'],r['true_fixed_weights'])))
            v=a['cases'][0]['probes']
            self.assertLess(v[1]['fit_weights'][1][2],.9)
            self.assertLess(v[2]['fit_weights'][1][2],0)
            self.assertEqual(v[2]['nonnegative_fit_weights'][1][2],0)
            self.assertGreater(v[2]['nonnegative_residual_norms'][1],.5)
