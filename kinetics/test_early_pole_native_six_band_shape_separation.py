from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_six_band_shape_separation import prob, run, tv


class SixBandShape(unittest.TestCase):
    def test_subset_complement_normalization_and_strict_separation(self):
        a=[(F(2),F(3)),(F(1),F(2))]
        self.assertEqual(prob(a,(0,)),(F(1,2),F(3,4)))
        b=[(F(1),F(1)),(F(3),F(3))]
        self.assertEqual(tv(a,b),((F(1,4),F(1,2)),(0,),(0,),[0],[1]))
        with self.assertRaises(ArithmeticError):
            tv(a,b[:1])

    def test_recovered_exact_native_support(self):
        path=Path(__file__).resolve().parent/'results'
        def p(n): return path/f'early-pole-native-{n}-2026-11-28.json'
        r=run(p('d8-all-bands-corridor'),p('lowest-d2d4-coefficient-boxes'),
              p('lowest-d8-coefficient-boxes'),p('six-band-normalized-order'))
        self.assertEqual(r,json.loads(p('six-band-shape-separation').read_bytes()))
        self.assertEqual(len(r['results']),8)
        for o in r['results']:
            a,b=map(F,o['box_exact'])
            self.assertGreater(a,0)
            self.assertGreaterEqual(b,a)
            self.assertEqual(o['positive_older_minus_newer_bands'],
                             r['q_bands'][:(2 if o['moment']==2 else 1)])
