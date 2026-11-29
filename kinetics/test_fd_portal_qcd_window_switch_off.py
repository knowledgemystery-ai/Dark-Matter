"""Verify the saved active and passive comparison and initial provenance."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_qcd_window_switch_off import EOS, PIN, run

DATA = Path(__file__).parent / 'results'


class PortalQCDWindow(unittest.TestCase):
    def test_invalid_inputs_rejected(self):
        with TemporaryDirectory() as folder:
            p = Path(folder) / 'wrong'
            p.write_text('unrelated source')
            with self.assertRaisesRegex(ValueError, 'Exact continuation'):
                run(p, p)

    def test_identical_restart_and_passive_invariants(self):
        a = json.loads((DATA / 'fd-portal-qcd-window-switch-off-2026-11-29.json').read_bytes())
        self.assertEqual(a['eos_sha256'], EOS)
        self.assertEqual(a['prior_sha256'], PIN)
        live, off = map(np.asarray, (a['live'], a['off']))
        np.testing.assert_allclose(live[0], off[0], rtol=0., atol=2e-15)
        self.assertEqual(live[0, 0], 1.20)
        self.assertAlmostEqual(live[-1, 0], 2.16)
        np.testing.assert_allclose(off[:, 5], off[0, 5], rtol=0., atol=5e-13)
        np.testing.assert_allclose(off[:, 7], off[0, 7], rtol=0., atol=5e-13)
        self.assertLess(a['off_chart_max_error'], 2e-8)
        self.assertLess(max(a['independent_extensive']['maximum_comparison_defects']), 8e-8)
        self.assertEqual(len(a['independent_extensive']['states']), len(live))
        self.assertGreater(a['passive_replay_tail_total'][0], a['live_tail_count'])
        self.assertLess(max(a['independent_state_defect']), 2e-7)
        self.assertLess(np.max(a['maximum_ledger_defects']), 2e-7)
        self.assertGreater(a['live_tail_entropy'], 0.)
        self.assertAlmostEqual(a['live_tail_count'], live[-1, 7]-off[-1, 7], places=12)
        self.assertLess(max(a['passive_replay_max_cumulative_rule_change']), 3e-7)
