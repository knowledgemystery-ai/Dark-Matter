import json
from pathlib import Path
from fractions import Fraction as F
import unittest

from early_pole_native_d8_last_upper_gap_plan import exact_path, SPAN


class GapPath(unittest.TestCase):
    def test_parent_crossing_is_not_a_fragment(self):
        a,b=SPAN
        c=(a+b)/2
        self.assertEqual(exact_path({(a,c):'left',(c,b):'right'}),['left','right'])
        with self.assertRaisesRegex(ArithmeticError,'precisely one'):
            exact_path({(a,c):'left',(c,b):'right',(a,b):'another exact path'})
        with self.assertRaisesRegex(ArithmeticError,'precisely one'):
            exact_path({(a,c):'left',(c,2*b):'partially overlapping parent'})

    def test_exact_adjacent_checkpoint_geometry(self):
        x=json.loads((Path(__file__).parent/'results'/'early-pole-native-d8-last-upper-gap-plan-2026-11-28.json').read_bytes())
        self.assertEqual(x['q'],SPAN)
        self.assertEqual(x['D8_native_panel_ids'],list(range(149,157)))
        self.assertEqual(x['new_radial_counts'],[32,64])
        e=x['D8_native_edges']
        self.assertEqual([e[0],e[-1]],SPAN)
        self.assertEqual(len(e),9)
        self.assertEqual(sum(F(b)-F(a) for a,b in zip(e[:-1],e[1:],strict=True)),F(e[-1])-F(e[0]))
        for n,ms in zip((2,6),x['older_complete_archive_paths'],strict=True):
            self.assertEqual(len(ms),2)
            for mesh in ms:
                a,b=zip(*mesh['intervals'],strict=True)
                self.assertEqual(len(a),n)
                self.assertEqual([a[0],b[-1]],SPAN)
                self.assertEqual(a[1:],b[:-1])


if __name__=='__main__':
    unittest.main()
