import json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestJumpOrigin(TestCase):
    def test_exhaustive_lane_and_flavor_partition(self):
        root=Path(__file__).parent/'results'
        r=json.loads((root/'fd-portal-nonthermal-elastic-jump-origin-2026-11-29.json').read_bytes())
        for v in r['partition'].values():
            M=np.array(v['signed_increments'])
            self.assertEqual(M.shape,(3,4,4))
            np.testing.assert_allclose(M.sum(axis=(0,1)),v['total'],rtol=3e-14)
            self.assertAlmostEqual(np.array(v['exact_activity_shares']).sum(),1.)
            self.assertGreater(M[:,0,0].sum()/M[:,:,0].sum(),.997)
        for a in r['actual_endpoints'].values():
            f,v=a['cases']
            self.assertLess(v['T'],f['T'])
            self.assertLess(v['tay_signed_error'],-.84)
            self.assertLess(abs(v['tay_signed_error']-f['tay_signed_error']),.005)
