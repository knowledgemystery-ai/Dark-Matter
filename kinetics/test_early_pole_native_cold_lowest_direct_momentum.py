import json
from pathlib import Path
import unittest

from early_pole_native_cold_lowest_direct_momentum import DATE,refine


class LowestDirectQ(unittest.TestCase):
    def test_replay_two_new_moments_and_conservative_boxes(self):
        root=Path(__file__).resolve().parent/'results'
        p=root/f'lowest-direct-q-moment-child-{DATE}'
        f=[p/f'mesh{i}.json' for i in (1,2)]
        X=refine(root,f)
        self.assertEqual(X,json.loads((root/f'early-pole-native-cold-lowest-direct-momentum-{DATE}.json').read_bytes()))
        self.assertTrue(all(a>6e-10 for a,b in X['D4_minus_D2_forward_then_inverse']))
        for x in X['by_mesh']:
            self.assertTrue(all(z['chosen_panel_width_share']>.97 for z in x['D2_then_D4'][0]))
        with self.assertRaisesRegex(ArithmeticError,'ordered meshes'):
            refine(root,f[:1])
        with self.assertRaisesRegex(ArithmeticError,'identical provenance'):
            refine(root,f[::-1])
