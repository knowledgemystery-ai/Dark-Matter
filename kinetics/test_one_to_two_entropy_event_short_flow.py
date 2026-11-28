import json
from pathlib import Path
import unittest


class ShortTrial(unittest.TestCase):
    def test_two_mesh_time_halving_energy_and_counts(self):
        d='2026-11-28'
        root=Path(__file__).parent/'results'
        for g in (0,2):
            a=json.loads((root/f'one-to-two-entropy-event-short-flow-g{g}-{d}.json').read_bytes())
            x=a['cases']
            self.assertEqual([v['scheduled_steps'] for v in x],[80,160]*3)
            for v in x:
                self.assertAlmostEqual(v['age'],1e-4,places=16)
                self.assertGreater(v['n_phi'],0)
                self.assertLess(v['gross_energy_tracking_relative_defect'],3e-10)
                self.assertLess(v['number_increment_relative_defect'],1e-10)
            for i in (2,4):
                self.assertLess(abs(x[i]['n_phi']/x[i+1]['n_phi']-1),6e-9)
