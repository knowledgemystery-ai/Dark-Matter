import json
from pathlib import Path
import unittest


class MassiveFiniteClock(unittest.TestCase):
    def test_total_and_cold_rates_can_have_opposite_sign(self):
        x=Path(__file__).parent/'results'
        p=x/'one-to-two-massive-donor-late-clocks-2026-11-29.json'
        q=json.loads(p.read_bytes())['cases']
        self.assertEqual([r['mass_label'] for r in q],[50,50,90,90])
        for v in q:
            self.assertGreater(v['late_total_rate'],0.)
            self.assertGreater(v['late_cold_projected_rate']*v['late_cold_direct_rate'],0.)
            if v['mass_label']==90:
                self.assertLess(v['late_cold_projected_rate'],0.)
                self.assertLess(v['cold_number_relative_interval_change'],-.007)
            else:
                self.assertGreater(v['late_cold_projected_rate'],0.)

    def test_mass_ratios_are_strongly_clock_dependent(self):
        p=Path(__file__).parent/'results'
        for tag in (50,90):
            d=json.loads((p/f'one-to-two-massive-donor-{tag}-fixed-flow-2026-11-29.json').read_bytes())
            self.assertLess(d['late_relative_time_refinement'],3.1e-6)
            a,b=d['cases'][-1]['comparison']
            self.assertGreater(a['massive_over_massless'],60)
            self.assertLess(b['massive_over_massless'],1.5)
