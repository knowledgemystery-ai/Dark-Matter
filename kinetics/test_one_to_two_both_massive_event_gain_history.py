import json
from pathlib import Path
import unittest

from one_to_two_both_massive_event_gain_history import run


class ArchivedGainTest(unittest.TestCase):
    def test_gain_vs_signed_cold_count(self):
        p=Path(__file__).parent/'results'
        x=run(p,p/'both-massive-fixed-flow-2026-11-29')
        self.assertEqual(x,json.loads((p/'one-to-two-both-massive-event-gain-history-2026-11-29.json').read_bytes()))
        a,b=x['cases']
        self.assertGreater(a['snapshots'][0]['positive_event_geometry_weight_fraction'],.03)
        self.assertLess(a['snapshots'][-1]['cold_q003']['net'],0)
        for t in b['snapshots']:
            self.assertEqual(t['initial_or_snapshot_positive_gain_events'],0)
            self.assertGreater(t['cold_q003']['net'],0)
            self.assertLess(t['relative_event_decomposition_residual'],3e-14)
