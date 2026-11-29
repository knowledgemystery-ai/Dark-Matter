"""Check matched-start scope and channel bookkeeping of the archived run."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_qcd_heat_channel_ablation import EOS, PIN, run

DATA = Path(__file__).parent / 'results'


class PortalHeatChannelAblation(unittest.TestCase):
    def test_admission(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / 'other'
            p.write_bytes(b'Mismatched archive')
            with self.assertRaisesRegex(ValueError, 'exact direct'):
                run(p, p)

    def test_attribution_and_matched_number_control(self):
        p = DATA / 'fd-portal-qcd-heat-channel-ablation-2026-11-29.json'
        d = json.loads(p.read_bytes())
        self.assertEqual(d['source_sha256'], PIN)
        self.assertEqual(d['eos_sha256'], EOS)
        self.assertLess(max(d['direct_defect']), 2e-7)
        self.assertLess(max(np.ravel(d['ablated_ledgers'])), 2e-7)
        self.assertGreater(d['timelike_only_change'][2], 0)
        self.assertGreater(d['timelike_only_change'][2], d['live_change'][2])
        self.assertGreater(d['live_change'][0], d['timelike_only_change'][0])
        self.assertLess(abs(d['combined_minus_timelike_same_restart'][7]), 3e-5)
        self.assertAlmostEqual(d['collision_off_change'][2], 0., places=13)
        for a in d['local_combined_channel_attribution']:
            self.assertAlmostEqual(a['elastic_only'][0], 0., places=12)
            self.assertGreaterEqual(a['elastic_only'][2], 0.)
            self.assertLess(a['elastic_entropy_identity_error'], 2e-12)
