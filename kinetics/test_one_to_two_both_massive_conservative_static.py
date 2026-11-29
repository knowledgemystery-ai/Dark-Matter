import json
from pathlib import Path
import unittest

from one_to_two_both_massive_conservative_static import run


class BothMassiveEventAdmission(unittest.TestCase):
    def test_retained_ledger_and_angular_number(self):
        p=Path(__file__).parent/'results'/'one-to-two-both-massive-static-2026-11-29.json'
        a=run()
        self.assertEqual(a,json.loads(p.read_bytes()))
        for v in a['cases']:
            b,c=v['rows']
            self.assertGreater(c['events'],b['events'])
            for u in (b,c):
                self.assertLess(u['thermal_balance_relative'],1e-13)
                self.assertLess(u['affine_energy_absolute'],2e-14)
                self.assertLess(max(map(abs,u['full_and_cold_direct_source_relative_errors'])),2e-6)
                self.assertGreater(u['stressed_limiter_fraction'],.5)
