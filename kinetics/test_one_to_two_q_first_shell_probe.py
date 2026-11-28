import json
from pathlib import Path
import unittest


class ShellProbe(unittest.TestCase):
    def test_source_screen_retains_failure_and_peak_not_converged(self):
        p=Path(__file__).parent/'results'/'one-to-two-q-first-shell-probe-2026-11-28.json'
        row=json.loads(p.read_bytes())['receiving_shell_comparison']
        self.assertEqual([x['receiving_shells'] for x in row],[100,150,180,240,360,480])
        self.assertFalse(row[0]['passes_3e_minus_5_cold_source_screen'])
        self.assertTrue(all(r['passes_3e_minus_5_cold_source_screen'] for r in row[1:]))
        self.assertGreater(abs(row[-1]['relative_peak_height_change']),.01)
        self.assertLess(abs(row[-1]['initial_cold_source_rel_error']),1e-7)
