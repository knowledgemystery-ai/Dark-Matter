import json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestWarmFamily(TestCase):
    def test_correction_and_mixed_partition_reconstruct(self):
        p=Path(__file__).parent/'results'/'fd-portal-nonthermal-warm-family-2026-11-29.json'
        r=json.loads(p.read_bytes())
        cases=r['cases']
        F=np.array([cases[k]['frozen_increment'] for k in ('both','pair','elastic')])
        A=np.array([cases[k]['finite_increment'][0] for k in ('both','pair','elastic')])
        self.assertEqual(r['warm_thresholds'],[16,24,32,40,48])
        self.assertTrue(np.all(np.diff(F[0,2:])<0.))
        d=A-F
        np.testing.assert_allclose(d[0,2:]/F[0,2:],r['total_correction_over_frozen'])
        np.testing.assert_allclose((d[0]-d[1]-d[2])[2:]/d[0,2:],r['mixed_over_signed_total_correction'])
        for w,case in r['q32_width_controls'].items():
            self.assertEqual(float(w),case['cases']['both']['warm_width'])
            self.assertTrue(0<case['mixed_over_signed_total']<1)
