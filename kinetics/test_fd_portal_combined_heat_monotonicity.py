"""Validate the analytic elastic occupation derivative and accepted scan controls."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest


from boost_axis_elastic_heat_reference import integrate, leptons
from fd_portal_combined_heat_monotonicity import PIN, run

DATA = Path(__file__).parent / 'results'


class PortalHeatMonotonicity(unittest.TestCase):
    def test_default_result_same_and_analytic_derivative(self):
        for T,R,e in ((.05,.6,-1.),(.30,1.2,2.),(.6882487043,.8,5.)):
            for m in leptons:
                def current(eta):
                    return integrate(T,T*R,eta,m,n=20,cut=35.)
                original = current(e)
                q,k=integrate(T,T*R,e,m,n=20,cut=35.,return_eta_tangent=True)
                self.assertEqual(q,original)
                h=2e-5
                fd=(current(e+h)-current(e-h))/(2*h)
                self.assertLess(abs(fd-k)/max(abs(k),abs(q),1e-290),1e-7)

    def test_exact_archive_admission(self):
        with TemporaryDirectory() as t:
            p=Path(t)/'not the pinned nulls'
            p.write_bytes(b'unrelated')
            with self.assertRaisesRegex(ValueError,'exact original nullcline'):
                run(p)

    def test_recorded_scan_controls(self):
        a=json.loads((DATA/'fd-portal-combined-heat-monotonicity-2026-11-29.json').read_bytes())
        self.assertEqual(a['archive_sha256'],PIN)
        self.assertEqual(len(a['rows']),25)
        minima=[x for p in a['rows'] for x in p['stationary_points']]
        self.assertEqual(len(minima),13)
        self.assertTrue(all(max(r['partial_heat'])<0. for r in minima))
        regular=[p['near_archived_heat_null'] for p in a['rows'] if 'near_archived_heat_null' in p]
        self.assertEqual(len(regular),10)
        self.assertTrue(all(x['normalized_derivative']>.78 for x in regular))
        for p in a['rows']:
            self.assertEqual(len(p['rows']),7)
            self.assertLess(max(p['mesh_difference_at_minimum']),5e-5)
            self.assertLess(p['fine_minimum']['analytic_to_finite_difference'],1e-6)
            self.assertTrue(all(r['partial_eta_derivative'][0]>0. for r in p['rows']))
            for r in p['stationary_points']:
                self.assertLess(abs(r['normalized_derivative']),1e-8)
                self.assertGreater(r['eta'],r['bracket'][0])
                self.assertLess(r['eta'],r['bracket'][1])
