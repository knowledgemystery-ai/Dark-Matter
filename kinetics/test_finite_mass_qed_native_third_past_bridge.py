import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_scalar_bridge_receipt import panels, run


HERE = Path(__file__).resolve().parent
ROOT = HERE / 'results' / 'native-third-past-bridge-2026-11-28'
COLD = 'finite-mass-qed-fixed-pole-cold-scalar-band-2026-11-28.json'


class NativeThirdPastBridge(unittest.TestCase):
    def test_exact_stock_bridge(self):
        reference = json.loads((ROOT / 'receipt.json').read_bytes())
        actual = run(ROOT, HERE / 'results' / COLD, 'past-bridge', (0, 1), '.gz', ('third',))
        self.assertEqual(json.loads(json.dumps(actual, allow_nan=False)), reference)
        row, = reference
        self.assertEqual(row['panels'], 158)
        self.assertEqual(row['past_or_future_counts'], [158, 0])
        self.assertLess(max(max(t) for t in row['mesh_relative_drift']), 3e-5)
        self.assertLess(max(row['charged_mesh_relative_drift']), 3e-5)

    def test_rejects_swapped_mesh_and_truncated_prefix(self):
        row, = json.loads((ROOT / 'receipt.json').read_bytes())
        source = ROOT / 'third-past-bridge-1.jsonl.gz'
        args = ('third', 'past-bridge')
        with self.assertRaisesRegex(ArithmeticError, 'Wrong archive'):
            panels(source, *args, 0, row['omega'], row['m'])
        with TemporaryDirectory() as td, gzip.open(source, 'rt', encoding='utf-8') as packed:
            lines = packed.readlines()
            path = Path(td) / 'truncated.jsonl'
            path.write_text(''.join(lines[:-1]), encoding='utf-8')
            with self.assertRaisesRegex(ArithmeticError, 'incomplete'):
                panels(path, *args, 1, row['omega'], row['m'])
