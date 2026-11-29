import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestQuadraticProfiles(TestCase):
    def test_actual_comparisons(self):
        p=Path(__file__).parent/'results'
        a=json.loads((p/'fd-portal-quadratic-transfer-2026-11-29.json').read_bytes())
        for q,x in a['cases'].items():
            f=gzip.decompress((p/x['file']).read_bytes())
            self.assertEqual(sha256(f).hexdigest(),x['raw_sha256'])
            v=json.loads(f)
            u=json.loads(gzip.decompress((p/x['reference']).read_bytes()))
            g=lambda a:np.array(a['finite_at_original_checkpoint'][0]['original_observables'])
            np.testing.assert_array_equal((g(v)-g(u))/g(u),x['moments']['original']['live_delta_over_reference'])
            self.assertEqual(v['radial'],int(q))
            self.assertLess(np.max(np.abs(v['energy_closure_relative_to_transferred_heat'])),2.2e-5)
            self.assertLess(abs(x['moments']['original']['live_delta_over_original_feedback'][-1]),.00027)
