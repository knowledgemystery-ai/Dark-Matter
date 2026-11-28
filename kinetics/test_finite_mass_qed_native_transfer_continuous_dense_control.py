from hashlib import sha256
import json
from pathlib import Path
import unittest

import numpy as np

D=Path(__file__).parent/'results'


class TestDenseIndependentControl(unittest.TestCase):
    def test_exact_archive_hash_and_independent_closure(self):
        q=json.loads((D/'native-fine-dense-continuous-control-p3-2026-11-28.json').read_bytes())
        files=D/'native-fine-dense-continuous-control-inputs'
        self.assertEqual(q['stock_and_candidate_sha256'],[sha256((files/p).read_bytes()).hexdigest()
            for p in ('stock-mesh2-panels-000-003.jsonl','candidate-2-003.json')])
        self.assertEqual(q['panel'],3)
        self.assertEqual(q['outer_order'],[6,12,12])
        a=np.array([r['coeff'] for r in q['node_terms']])
        self.assertEqual(a.shape,(6,3,3))
        np.testing.assert_array_equal(a.sum(axis=0),q['continuous_coefficients'])
        s,g=q['three_distinct_evaluator_differences']
        self.assertLess(max(s.values()),1.5e-10)
        self.assertLess(max(g.values()),5e-15)


if __name__=='__main__':
    unittest.main()
