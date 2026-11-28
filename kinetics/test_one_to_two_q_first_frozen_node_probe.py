"""Verify source invariance independently of the response peak."""
import json
from pathlib import Path
import unittest


class FrozenNodes(unittest.TestCase):
    def test_two_anchors_retain_identical_direct_source_when_remapped(self):
        p = Path(__file__).parent/'results'/'one-to-two-q-first-frozen-node-probe-2026-11-28.json'
        anchors=json.loads(p.read_bytes())['anchors']
        self.assertEqual([(a['anchor_receiving_shells'],a['same_positive_qE_samples']) for a in anchors],
                         [(240,81046),(480,318056)])
        for a in anchors:
            rows=a['receiving_comparison']
            self.assertEqual({x['unchanged_event_sha256'] for x in rows},{a['exact_event_sha256']})
            self.assertEqual(len({x['direct_cold_source_before_receiving'] for x in rows}),1)
            self.assertLess(rows[0]['relative_uniform_ray_peak_height'],-.14)
        coarse, fine = [a['receiving_comparison'][3]['relative_uniform_ray_peak_height'] for a in anchors]
        self.assertGreater(coarse,.05)
        self.assertLess(abs(fine),.02)
