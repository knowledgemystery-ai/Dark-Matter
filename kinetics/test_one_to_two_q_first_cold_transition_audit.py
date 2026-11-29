import json
from pathlib import Path
import unittest


ROOT=Path(__file__).parent/'results'


class ColdTransition(unittest.TestCase):
    def test_sharp_transition_hides_true_peak(self):
        p=ROOT/'one-to-two-q-first-cold-transition-audit-2026-11-29.json'
        v=json.loads(p.read_bytes())['comparison'][-1]
        self.assertGreater(v['maximum_on_raw_projection_at_q'],2*v['nearest_true_peak_q'])
        self.assertGreater(v['analytic_hat_volume_over_cell_at_reported_peak'],2.9)
        self.assertLess(abs(v['direct_exact_donor_divided_by_hat_volume_at_reported_peak']-
                            v['original_continuum_ratio_at_reported_peak']),.015)

    def test_warm_refinement_reduces_cold_static_discrepancy(self):
        p=ROOT/'one-to-two-q-first-tapered-cold-receiving-2026-11-29.json'
        values=json.loads(p.read_bytes())['comparison']
        rows={(r['cold_strength'],r['extra_warm_shells']):r for r in values}
        self.assertLess(rows[(4,0)]['peak_relative_height_error'],-.1)
        for k in ((4,42),(8,42)):
            self.assertLess(abs(rows[k]['peak_relative_height_error']),.01)
            self.assertLess(abs(rows[k]['on_common_anchor']['peak_relative_height_error']),.01)
            self.assertLess(abs(rows[k]['projection_volume_factor']-1),.001)
