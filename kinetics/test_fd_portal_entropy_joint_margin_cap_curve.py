import json
from pathlib import Path
import unittest

from fd_portal_entropy_joint_margin_cap_curve import run

D=Path(__file__).parent/'results'


class TestFixedAreaDifferentCaps(unittest.TestCase):
    def test_curve_independent_replay_and_same_budget(self):
        a=json.loads((D/'fd-portal-entropy-joint-margin-cap-curve-2026-11-28.json').read_bytes())
        self.assertEqual(a,run(D))
        z=a['shared_cases']
        self.assertTrue(all(x['common_area_ceiling']==z[0]['common_area_ceiling'] for x in z))
        self.assertTrue(all(x['actual_area']<x['common_area_ceiling'] for x in z))
        self.assertGreater(z[-1]['shared_margin_interval'][0]/z[0]['shared_margin_interval'][1],47.)

    def test_upper_end_matches_original_joint_certificate(self):
        p=json.loads((D/'fd-portal-entropy-joint-matrix-margin-2026-11-28.json').read_bytes())
        q=json.loads((D/'fd-portal-entropy-joint-margin-cap-curve-2026-11-28.json').read_bytes())['shared_cases'][-1]
        self.assertEqual(q['shared_margin_interval'],p['shared_margin_interval'])


if __name__=='__main__':
    unittest.main()
