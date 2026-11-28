from pathlib import Path
import json
import unittest


class ShapeComparison(unittest.TestCase):
    def test_cdf_bounded_by_tv_and_late_shape_change_is_resolved(self):
        p=Path(__file__).parent/'results'/'one-to-two-two-geometry-shell-shape-2026-11-28.json'
        t=json.loads(p.read_bytes())['comparisons']
        self.assertEqual([z['tGamma'] for z in t],[.01,.02])
        for r in t:
            f=r['both_geometry_shape_at_finest']
            self.assertLessEqual(f['max_cumulative_share_difference'],f['total_variation'])
            for n in ('q_first_time_shape','angle_time_shape'):
                self.assertLess(r[n]['total_variation'],4e-7)
        self.assertGreater(t[-1]['both_geometry_shape_at_finest']['total_variation'],.01)
