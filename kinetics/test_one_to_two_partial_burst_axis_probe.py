from pathlib import Path
import json
import unittest


class PartialBurstAxis(unittest.TestCase):
    def test_daughter_grid_changes_burst_at_fixed_raw_event_geometry(self):
        d='2026-11-28'
        p=Path(__file__).parent/'results'/f'one-to-two-partial-burst-axis-probe-{d}.json'
        r=json.loads(p.read_bytes())
        self.assertEqual(len(r['probes']),6)
        z={x['arm']:x for x in r['probes']}
        a=z['daughter_coarse']
        self.assertEqual(a['event_geometry'],r['original_fine_event_geometry'])
        t=a['comparisons'][1]
        self.assertEqual(t['age'],.03)
        self.assertLess(t['number_ratio_to_baseline'],.04)
        self.assertLess(t['cold_fraction'],.2)
        self.assertGreater(t['baseline_cold_fraction'],.95)
        self.assertLess(z['angle_fine']['comparisons'][1]['number_ratio_to_baseline'],.75)
