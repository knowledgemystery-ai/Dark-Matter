import json
from pathlib import Path
import unittest

from one_to_two_massive_donor_adapted_grid_receipt import run


class AdaptedG240Test(unittest.TestCase):
    def test_receipt_reduces_exact_raws(self):
        p=Path(__file__).parent/'results'
        a=run(p,p)
        self.assertEqual(a,json.loads((p/'one-to-two-massive-donor-adapted-grid-2026-11-29.json').read_bytes()))
        self.assertLess(max(a['qE_order_relative_late_number_changes']),1e-6)
        for rows in a['rows'].values():
            for r in rows:
                self.assertLess(r['late_cold_direct_event_rate'],0)
                self.assertGreater(r['clocks'][-1]['total_N_prime'],0)
