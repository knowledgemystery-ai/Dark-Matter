from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from fd_portal_entropy_third_held_view import evaluate


class ThirdView(unittest.TestCase):
    def test_exact_refined_failure_not_hidden(self):
        P=[[[2,0],[0,2]]]
        data=[dict(normalized_reference_form=A,normalized_interval_excess_forms=P) for A in
              ([[-3,0],[0,-3]],[[-3,0],[0,-3]],[[-1,0],[0,-3]])]
        a=evaluate(data,[F(1,2)],F(1,2))
        self.assertEqual([x['strict'] for x in a['independently_verified_strict_certificate_by_view']],[True,True,False])
        self.assertEqual(a['independently_verified_strict_certificate_by_view'][-1]['determinant'],F(-3,4))

    def test_exact_new_archive_keeps_prior_profile_scope(self):
        p=Path(__file__).parent/'results'/'fd-portal-entropy-third-held-view-2026-11-28.json'
        a=json.loads(p.read_bytes())
        self.assertEqual(len(a['third_view']['rows']),1)
        self.assertEqual(len(a['third_view']['rows'][0]['exact_binary_widths']),8)
        self.assertEqual(a['numeric_settings']['local_gauss_order'],9)
        for z in a['tests']:
            v=z['independently_verified_strict_certificate_by_view']
            self.assertEqual(len(v),3)
            self.assertTrue(all(x['strict'] for x in v[:2]))
            for x in v:
                d=F(x['determinant'])
                y=list(map(F,x['both_diagonal_entries']))
                self.assertEqual(x['strict'],max(y)<0 and d>0)


if __name__=='__main__':
    unittest.main()
