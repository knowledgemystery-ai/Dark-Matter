import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestLinearProfiles(TestCase):
    def test_rank_and_archive(self):
        p=Path(__file__).parent/'results'
        r=json.loads((p/'fd-portal-linear-transfer-comparison-2026-11-29.json').read_bytes())
        f=lambda a:np.asarray(a['finite_at_original_checkpoint'][0]['original_observables'])
        for n,k in r['cases'].items():
            b=json.loads(gzip.decompress((p/k['reference_file']).read_bytes()))
            for mode,row in k['experiments'].items():
                raw=gzip.decompress((p/row['file']).read_bytes())
                self.assertEqual(sha256(raw).hexdigest(),row['raw_sha256'])
                a=json.loads(raw)
                self.assertEqual(a['linear_transfer_mode'],mode)
                self.assertEqual(a['radial'],int(n))
                np.testing.assert_array_equal((f(a)-f(b))/f(b),row['moments']['original']['live_delta_over_live'])
                self.assertLess(np.max(np.abs(a['energy_closure_relative_to_transferred_heat'])),2.2e-5)
                if mode=='both':
                    self.assertLess(abs(row['moments']['original']['live_delta_over_abs_original_feedback'][-1]),.05)
