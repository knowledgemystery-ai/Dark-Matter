import json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestLateContinuation(TestCase):
    def test_checkpoints_and_readout_are_separate(self):
        p=Path(__file__).parent/'results'/'fd-portal-nonthermal-continuation-2026-11-29.json'
        c=json.loads(p.read_bytes())['cases']
        self.assertEqual(set(c),{'12','24','later-readout'})
        for name,a in c.items():
            self.assertEqual(a['stop_visible_chart_temperature'],.0098)
            self.assertEqual(a['segments'],32)
            self.assertEqual(a['appended_time_panels'],24 if name=='24' else 12)
        self.assertEqual(c['12']['frozen_at_original_checkpoint'],c['24']['frozen_at_original_checkpoint'])
        self.assertEqual(c['12']['finite_at_original_checkpoint'],c['24']['finite_at_original_checkpoint'])
        self.assertGreater(c['later-readout']['observable_terminal_redshift'],c['12']['observable_terminal_redshift'])
        a,b=c['12']['finite_at_original_checkpoint'][0],c['later-readout']['finite_at_original_checkpoint'][0]
        self.assertEqual(a['transferred_heat'],b['transferred_heat'])
        self.assertEqual(a['visible_entropy_shift'],b['visible_entropy_shift'])
        self.assertEqual(a['original_observables'][0],b['original_observables'][0])
        self.assertTrue(np.isfinite(np.array(c['24']['finite_increment'])).all())
