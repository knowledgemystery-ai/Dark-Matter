import json
from pathlib import Path
import unittest

from one_to_two_massive_yukawa_clocks import spin_trace


class YukawaClockTest(unittest.TestCase):
    def test_shape_and_time_provenance(self):
        root=Path(__file__).parent/'results'
        for tag,wplus,wminus in ((50,1.6875,.1875),(90,.6859,.0019)):
            path=root/f'one-to-two-massive-yukawa-clocks-{tag}-2026-11-29.json'
            a=json.loads(path.read_bytes())
            self.assertAlmostEqual(spin_trace(tag/100,'scalar')['width_ratio'],wplus)
            self.assertAlmostEqual(spin_trace(tag/100,'pseudoscalar')['width_ratio'],wminus)
            self.assertTrue(all(r['exact_endpoint_bitwise_match'] for r in a['replays']))
            self.assertLess(a['selected_time_pair_N_or_cold_max_relative_change'],.006)
            u=a['replays'][-1]['cases'][0]['clocks']
            v=(a['short_refinements'] or a['replays'])[-1]['cases'][-1]['clocks']
            for x,y in zip(u,v,strict=True):
                self.assertGreater(x['ratio_to_massless'],1)
                self.assertLess(y['ratio_to_massless'],1)
                self.assertGreater(y['local_partial_step'],0)
            if tag==90:
                self.assertGreater(a['largest_original_time_refinement_N_or_cold_relative_change'],.006)
                self.assertEqual([z['steps'] for z in a['short_refinements']],[32000,64000])
                self.assertLess(u[-1]['cold_N_q003'],u[0]['cold_N_q003'])
                self.assertGreater(v[-1]['cold_N_q003'],v[0]['cold_N_q003'])
