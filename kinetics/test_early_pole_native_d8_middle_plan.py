import json
from pathlib import Path
import unittest

from early_pole_native_d8_middle_plan import DATE,Q,TARGET,run


class NativeMiddleGeometry(unittest.TestCase):
    def test_missing_middle_geometry_is_separate_from_both_admitted_apertures(self):
        p=Path(__file__).resolve().parent/'results'
        a=json.loads((p/f'early-pole-native-d8-middle-plan-{DATE}.json').read_bytes())
        self.assertEqual(run(p),a)
        self.assertEqual(a['q'],Q)
        self.assertEqual(a['stock_full_original_panels'],list(range(68,120)))
        self.assertEqual(a['exact_clipped_panel_ids'],list(range(69,121)))
        self.assertEqual(a['coarse_stock_canary_original_id'],TARGET)
        self.assertTrue(a['exact_D4_prior_number_net_box'][0]>0.)
