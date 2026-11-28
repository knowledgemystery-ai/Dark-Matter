import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from finite_mass_qed_native_transfer_continuous_azimuth_panel import run

D=Path(__file__).parent/'results'
DATE='2026-11-28'


class TestContinuousNativePanels(unittest.TestCase):
    def test_inputs_outputs_and_exact_moment_close(self):
        for j in (2,227):
            r=json.loads((D/f'native-fine-transfer-continuous-azimuth-panel-{j}-{DATE}.json').read_bytes())
            p=(D/f'transfer-p{j}-az34-q4-{DATE}.json').read_bytes()
            self.assertEqual(r['archived_stock_sha256'],hashlib.sha256(p).hexdigest())
            a=json.loads(p)
            self.assertEqual(r['q'],a['span'])
            self.assertEqual(r['outer_orders'],[4,8,8])
            self.assertEqual(len(r['node_terms']),4)
            rows=np.array([v['coefficients'] for v in r['node_terms']])
            np.testing.assert_array_equal(rows.sum(axis=0),r['coefficients'])
            self.assertLess(r['maximum_moment_relative_difference'],5e-12)
            self.assertLess(r['maximum_charged_relative_difference'],5e-12)

    def test_mismatched_old_panel_rejected_before_any_compute(self):
        # setup() uses its two exact native original archives.
        with TemporaryDirectory() as t:
            r=Path(t)
            for i in (0,1):
                name=f'fine-transfer-bridge-{i}.jsonl.gz'
                (r/name).write_bytes((D/name).read_bytes())
            s=json.loads((D/f'transfer-p2-az34-q4-{DATE}.json').read_bytes())
            s['order'][0]=6
            (r/f'transfer-p2-az34-q4-{DATE}.json').write_text(json.dumps(s))
            with self.assertRaisesRegex(ArithmeticError,'original'):
                run(r,2)


if __name__=='__main__':
    unittest.main()
