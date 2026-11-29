import json
from pathlib import Path
import unittest

from one_to_two_both_massive_initial_temperature_gain import run


class SeedTemperatureGain(unittest.TestCase):
    def test_event_permission_does_not_imply_resolved_mode(self):
        p=Path(__file__).parent/'results'/'one-to-two-both-massive-initial-temperature-gain-2026-11-29.json'
        r=run()
        self.assertEqual(r,json.loads(p.read_bytes()))
        a,b=r['cases']
        self.assertTrue(.985<b['critical_seed_temperature_ratio']<.99)
        x={z['xi']:z for z in b['rows']}
        self.assertFalse(x[.99]['positive_gain_allowed_by_parent_cutoff'])
        self.assertGreater(x[.98]['spontaneous_share_in_event_positive_gain_region'],.03)
        self.assertIsNone(x[.98]['q_peak'])
        self.assertGreater(x[.95]['sampled_refined_positive_local_gain_peak_per_width'],30)
