import json
from pathlib import Path
import unittest


class FixedFlavorAttribution(unittest.TestCase):
    def test_signed_local_and_finite_response(self):
        p=Path(__file__).parent/'results'/'fd-portal-fixed-flavor-weight-sensitivity-2026-11-29.json'
        q=json.loads(p.read_bytes())
        for z in q['states']:
            for r in z['rows']:
                self.assertLess(r['largest_refined_eta_difference'],3e-8)
                for x in r['attributions']:
                    b=x['implicit_derivative']
                    self.assertLess(abs(x['centered_numeric_derivative']-b),max(1.4e-6,.0031*abs(b)))
                    for a in x['modified_nulls']:self.assertGreater(a['entropy'],0)
        a=q['states'][1]['rows'][1]['attributions'][1]['modified_nulls'][0]
        self.assertAlmostEqual(a['eta_change'],.0295622,places=6)
