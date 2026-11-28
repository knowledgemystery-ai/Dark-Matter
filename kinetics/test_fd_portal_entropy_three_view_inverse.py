from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from fd_portal_entropy_three_view_inverse import witness


class ThreeViewInverse(unittest.TestCase):
    def test_rational_repair_only_if_needed(self):
        matrices=[dict(normalized_reference_form=H,
                       normalized_interval_excess_forms=[[[2,0],[0,2]],[[0,0],[0,0]]])
                  for H in ([[-3,0],[0,-3]],[[-3,0],[0,-3]],[[-1,0],[0,-3]])]
        data=witness(matrices,[F('0.4'),F(0)],[F('0.7'),F(0)],[F(1),F(1)],F(1),F(0),F(1))
        self.assertFalse(data['previous_witness_still_strict_all_three'])
        a,b=data['mixing_amount_enclosure']
        self.assertTrue(a<=F(1,3)<b and b-a==F(1,2**65))
        self.assertTrue(all(r['strict'] for r in data['exact_new_evaluation']['independently_verified_strict_certificate_by_view']))

    def test_archived_third_view_did_not_change_both_certified_endpoints(self):
        src=Path(__file__).parent/'results'/'fd-portal-entropy-three-view-inverse-2026-11-28.json'
        a=json.loads(src.read_bytes())
        lo,hi=map(F,a['exact_cap_enclosure'])
        self.assertTrue(a['previous_witness_still_strict_all_three'])
        self.assertEqual(a['mixing_amount_enclosure'],['0','0'])
        self.assertTrue(F('13.839731')<lo<=hi<F('13.839750'))
        self.assertLessEqual(F(a['exact_three_view_clock_spend']),F(a['original_common_clock_area']))


if __name__=='__main__':
    unittest.main()
