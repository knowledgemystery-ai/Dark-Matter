from pathlib import Path
import json
import unittest


class OnsetReceipt(unittest.TestCase):
    def test_both_finite_geometries_share_all_sampled_crossing_windows(self):
        p=Path(__file__).parent/'results'/'one-to-two-conservative-onset-2026-11-28.json'
        a=json.loads(p.read_bytes())
        u,v=a['comparisons']
        for k in ('cold_share_half_bracket','cold_share_point9_bracket','cold_mass_point001_bracket'):
            self.assertEqual(u[k],v[k])
            self.assertAlmostEqual(u[k][1]-u[k][0],a['sampling_spacing'])
        for r in (u,v):
            self.assertTrue(r['exact_terminal_restart_matches_direct'])
            self.assertLess(r['relative_energy_reclosure'],2e-14)
            self.assertGreater(r['zero_point_zero_two_cold_absolute_number']/r['zero_point_zero_one_cold_absolute_number'],300)
