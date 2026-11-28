import json
from pathlib import Path
import unittest

from fd_portal_entropy_minimum_slew_budget import decide

D=Path(__file__).parent/'results'
DATE='2026-11-28'


class TestExactFiniteBudgetFromMatrices(unittest.TestCase):
    def test_recovers_frozen_matrix_budget(self):
        a=(D/f'fd-portal-entropy-minimum-slew-matrices-{DATE}.json').read_bytes()
        r=decide(a)
        old=json.loads((D/f'fd-portal-entropy-minimum-slew-budget-{DATE}.json').read_bytes())
        self.assertEqual(json.loads(json.dumps(r)),old)
        self.assertEqual(len(r['rows']),2)
        self.assertEqual(len(r['edges']),9)
        for q in r['rows']:
            lo,hi=q['slew_interval']
            self.assertGreater(lo,4)
            self.assertLess(hi,16)
            self.assertLess(hi-lo,.001)
            self.assertLess(q['strict_feasible_cost'],q['held_cost_ceiling'])
            self.assertGreater(q['rational_primal_determinant'],0.)
            self.assertLess(hi,q['reference_witness_slew'])


if __name__=='__main__':
    unittest.main()
