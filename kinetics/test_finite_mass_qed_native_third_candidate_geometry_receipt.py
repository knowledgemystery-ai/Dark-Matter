import json
from pathlib import Path
import unittest

from finite_mass_qed_native_third_candidate_geometry_receipt import run

D=Path(__file__).parent/'results'


class TestAllThirdScalarNodes(unittest.TestCase):
    def test_same_336_exact_panel_set_and_signs(self):
        a=json.loads((D/'native-third-transfer-candidate-node-geometry-2026-11-28.json').read_bytes())
        self.assertEqual(a,run(D))
        z=a['checked_outer_scalar_rules']
        self.assertEqual([q['counts'] for q in z],[[892,452],[1338,678]])
        self.assertEqual([q['q_order'] for q in z],[4,6])
        for j in z:
            self.assertEqual([a['panel'] for a in j['nearest_to_crossing_before_after']],[222,223])
            self.assertGreater(j['nearest_to_crossing_before_after'][1]['absolute_distance'],0.)
            self.assertLess(j['max_naive_relative_subtraction_difference_before_after'][1],6e-9)


if __name__=='__main__':
    unittest.main()
