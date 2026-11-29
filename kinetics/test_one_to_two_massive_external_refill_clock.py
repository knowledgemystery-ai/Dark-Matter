import json
from pathlib import Path
import unittest

from one_to_two_massive_external_refill_clock_receipt import run


class ExternalClockControl(unittest.TestCase):
    def test_distinct_reservoirs_and_matching_collision_age(self):
        p=Path(__file__).parent/'results'
        r=run(p/'massive-external-refill-clock-2026-11-29')
        self.assertEqual(r,json.loads((p/'one-to-two-massive-external-refill-clock-2026-11-29.json').read_bytes()))
        self.assertLess(r['max_relative_count_change_on_halving_step'],1e-4)
        for row in r['results']:
            a,b=row['comparison']
            self.assertTrue(1.02<b['fixed_over_scaled']<1.04)
            self.assertTrue(1.9<b['fixed_over_closed']<2.0)
            self.assertTrue(b['late_or_early_signed_cold_rates'][0]<0<min(b['late_or_early_signed_cold_rates'][1:]))
            self.assertLess(b['cold_number_by_mode'][0],a['cold_number_by_mode'][0])
            for i in (1,2):self.assertGreater(b['cold_number_by_mode'][i],a['cold_number_by_mode'][i])
