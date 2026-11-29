"""Test explicit positive same-moment distributions and the held rate split."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from fd_portal_three_moment_nonuniqueness import PIN, run

RESULTS=Path(__file__).parent/'results'


class PortalThreeMomentNonuniqueness(unittest.TestCase):
    def test_same_moments_different_tail_and_rates(self):
        r=json.loads((RESULTS/'fd-portal-three-moment-nonuniqueness-2026-11-29.json').read_bytes())
        self.assertEqual(r['prior_sha256'],PIN)
        first, second=r['cases']
        for case in r['cases']:
            self.assertLessEqual(max(abs(np.asarray(case['null_coefficients']))),1.+1e-14)
            self.assertLess(case['directed_rate_order_discrepancy'],2e-7)
            for row in case['shapes']:
                np.testing.assert_allclose(row['relative_to_center'][:3],0.,rtol=0.,atol=4e-12)
                self.assertTrue(np.all(np.asarray(row['rate'])>0.))
        self.assertLess(first['shapes'][0]['relative_to_center'][3],-.03)
        self.assertGreater(first['shapes'][2]['relative_to_center'][3],.03)
        low,_,high=second['shapes']
        self.assertGreater(high['rate'][1][1]/low['rate'][1][1]-1.,.0014)
        self.assertGreater(second['inverse_energy_relative_symmetric_slope'],first['inverse_energy_relative_symmetric_slope'])

    def test_exact_input_required(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'wrong'
            p.write_bytes(b'invalid')
            with self.assertRaisesRegex(ValueError,'Exact lower-temperature'):
                run(p,p)


    def test_endpoint_is_not_a_uniform_sensitivity_bound(self):
        values=[]
        for T in (15,24,35):
            path=RESULTS/f'fd-portal-three-moment-nonuniqueness-0{T}-GeV-2026-11-29.json'
            d=json.loads(path.read_bytes())
            self.assertEqual(d['visible_T'],T/1000.)
            for case in d['cases']:
                self.assertLess(case['directed_rate_order_discrepancy'],2e-7)
                for r in case['shapes']:
                    np.testing.assert_allclose(r['relative_to_center'][:3],0.,atol=4e-12,rtol=0.)
            lo,_,hi=d['cases'][1]['shapes']
            values.append(hi['rate'][1][1]/lo['rate'][1][1]-1.)
        self.assertLess(values[0],values[1])
        self.assertLess(values[1],values[2])
        self.assertGreater(values[2],.036)
