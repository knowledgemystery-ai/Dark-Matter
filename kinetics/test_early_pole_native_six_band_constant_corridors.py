from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import unittest

from early_pole_native_six_band_constant_corridors import inspection, LOW_Q


class SixBandCorridors(unittest.TestCase):
    def setUp(self):
        p=Path(__file__).resolve().parent/'results'
        d='2026-11-28'
        with gzip.open(p/f'early-pole-native-six-band-constant-corridors-{d}.json.gz','rb') as a:
            self.r=json.load(a)
        self.old=json.loads((p/f'early-pole-native-d8-full-held-corridor-{d}.json').read_bytes())

    def test_strict_lower_aperture_rows(self):
        n=F(4)
        u=inspection((F(2),F(3)),(F(1),F(2)),8,0,LOW_Q,n)
        self.assertEqual(u['held_net_exact'],['1','6'])
        self.assertEqual(u['neutrality_exact'],['1','3'])
        with self.assertRaises(ArithmeticError):
            inspection((F(2),F(3)),(F(1),F(2)),8,0,LOW_Q,F(3))
        self.assertEqual([z['held_sign'] for z in self.r['added_lower_signed_rows']],
                         [-1,1,1,1,1,1,1])
        self.assertEqual(len(self.r['admitted_all_local_rows']),42)
        self.assertEqual(len(self.r['admitted_integrated_rows']),7)

    def test_distinguish_neither_contained_whole_window_and_unchanged_local(self):
        old=next(w for w in self.old['constant_windows'] if w['moment_count_up_to']==3)
        new=next(w for w in self.r['windows'] if w['moment_count_up_to']==3)
        self.assertTrue(new['local_window_unchanged'])
        old_l,old_h=map(F,old['constant_open_occupation_exact'])
        new_l,new_h=map(F,new['whole']['shared_open_occupation_exact'])
        a,b=F('2.318e-9'),F('2.914e-9')
        self.assertTrue(new_l<a<old_l<new_h<b<old_h)
        old_center=next(c for c in self.old['charts'] if c['level']==4)['observed_moments'][2]
        new_number=next(c for c in self.r['admitted_integrated_rows'] if c['level']==2)
        # Compare to the opposite edge, not just leave the guaranteed corridor.
        self.assertLess(a,F(old_center['exact_neutral_occupation_bounds'][0]))
        self.assertGreater(b,F(new_number['neutrality_exact'][1]))
