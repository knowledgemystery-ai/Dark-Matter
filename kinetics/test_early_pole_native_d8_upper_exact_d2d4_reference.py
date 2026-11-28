import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from early_pole_native_d8_upper_exact_d2d4_reference import DATE,SPLIT,finish,prep


class ExactUpperBaseline(unittest.TestCase):
    def test_hold_four_original_topology_contracts(self):
        root=Path(__file__).resolve().parent/'results'
        with TemporaryDirectory() as d:
            for k in (2,4):
                j,p=SPLIT[k]
                for m in (1,2):
                    x=prep(root,Path(d),k,m)[-1]
                    self.assertEqual(x['recalculated_panel_indices'],[j,j+1])
                    self.assertEqual(x['edges'][j:j+3],p)
            self.assertFalse(list(Path(d).iterdir()))

    def test_replay_complete_reference_aperture(self):
        p=Path(__file__).resolve().parent/'results'
        r=p/f'early-pole-native-d8-upper-exact-d2d4-reference-{DATE}.json'
        a=finish(p,p/f'd8-upper-exact-d2d4-patches-{DATE}')
        self.assertEqual(a,json.loads(r.read_bytes()))
        for b in a['charts']:
            for x in b['by_mesh']:
                self.assertTrue(min(x['raw_coverage_fraction_on_this_chart'])>.8)
