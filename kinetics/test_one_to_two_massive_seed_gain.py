import json
from pathlib import Path
import unittest

from one_to_two_massive_seed_gain import run


class MassiveSeedGain(unittest.TestCase):
    def test_independent_number_and_threshold(self):
        a,b,c,d,e=run()['rows']
        self.assertTrue(148<c['prescribed_width_peak']/a['prescribed_width_peak']<149)
        self.assertTrue(1.16<c['initial_seeded_total_number_slope_per_width']/a['initial_seeded_total_number_slope_per_width']<1.18)
        self.assertLess(c['pseudoscalar_peak_per_reference_width'],a['pseudoscalar_peak_per_reference_width'])
        self.assertIsNone(e['prescribed_width_peak'])
        self.assertAlmostEqual(e['pseudoscalar_peak_per_reference_width'],272.7145867,places=5)
        p=Path(__file__).parent/'results'/'one-to-two-massive-donor-q-coordinate-2026-11-29.json'
        old=json.loads(p.read_bytes())['cases']
        for x,y in zip((a,b,c),[old[i]['seeded'] for i in (0,2,3)],strict=True):
            self.assertLess(abs(x['initial_seeded_number_slope_q001']/y['direct_q_E']-1),2e-8)
