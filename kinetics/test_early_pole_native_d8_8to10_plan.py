import json
from pathlib import Path
import unittest

from early_pole_native_d8_8to10_checkpoint_pack import expected_paths
from early_pole_native_d8_8to10_plan import run
from early_pole_native_d8_8to10_weighted_run import context

D=Path(__file__).parent/'results'


class TestD8NextExactAperture(unittest.TestCase):
    def test_known_30_clipped_support_and_older_signs(self):
        a=run(D)
        self.assertEqual(a,json.loads((D/'early-pole-native-d8-8to10-plan-2026-11-28.json').read_bytes()))
        self.assertEqual(a['q'],[8e-6,1e-5])
        self.assertEqual(a['exact_clipped_panel_ids'],list(range(120,150)))
        self.assertEqual(a['coarse_stock_canary_original_id'],133)
        self.assertTrue(all(hi<0 for lo,hi in a['older_held_number_boxes']))

    def test_distinct_pinned_stock_metadata(self):
        for m,k in ((1,4),(2,8)):
            c,p=context(D,m)
            self.assertEqual(c[0]['exact_scope'],'D8-8to10-weighted-only')
            self.assertEqual(c[0]['mesh'][0],k)
            self.assertEqual(c[1].index(p['coarse_canary_original_bounds'][0]),134)
            self.assertEqual(len(expected_paths(m)),30*k)


if __name__=='__main__':
    unittest.main()
