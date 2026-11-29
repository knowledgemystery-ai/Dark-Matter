import gzip,json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestSpectralBox(TestCase):
    def test_each_reciprocal_witness_preserves_its_declared_functionals(self):
        p=Path(__file__).parent/'results'/'fd-portal-nonthermal-elastic-spectral-box-2026-11-29.json.gz'
        for case in json.loads(gzip.decompress(p.read_bytes()))['cases'].values():
            A=np.asarray(case['per_bin'])
            for k,rec in enumerate(case['optimizations']):
                x=np.asarray(rec['witness'])
                self.assertTrue(np.all(abs(x)<=1))
                z=.01*(x@A)/A.sum(axis=0)
                np.testing.assert_allclose(z,rec['signed_change_over_reference'],atol=2e-14,rtol=5e-9)
                self.assertTrue(np.all(abs(z[rec['held_columns']])<1e-9))
                if k:
                    self.assertIn(5,rec['held_columns'])
                    self.assertGreater(z[rec['maximized_column']],0.)
