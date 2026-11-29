import gzip
import hashlib
import json
from pathlib import Path
import unittest


class FullReplay(unittest.TestCase):
    def test_exact_trace_and_metrics(self):
        d=Path(__file__).parent/'results'
        b=d/'one-to-two-factorized-full-replay-2026-11-29.json'
        payload=gzip.decompress(b.with_suffix('.json.gz').read_bytes())
        value=json.loads(payload);r=json.loads(b.read_bytes())
        self.assertEqual(hashlib.sha256(payload).hexdigest(),r['original_trace_sha256'])
        self.assertEqual(value['steps'],8000)
        self.assertEqual(len(value['terminal_state']),360)
        for k in ('generated_relative_difference','normalized_terminal_distance','paired_count_relative_error','energy_budget_relative_to_gross'):
            self.assertEqual(value[k],r[k])
            self.assertLess(value[k],2e-10)
