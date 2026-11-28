import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_transfer_high_azimuth_past_receipt import run as past
from finite_mass_qed_native_transfer_two_panel_signed_budget import run

D=Path(__file__).parent/'results'
DATE='2026-11-28'


class TestOppositeSignPanels(unittest.TestCase):
    def test_integrated_p2(self):
        f=[D/f'transfer-p2-az34-q{m}-{DATE}.json' for m in (4,6)]
        r=past(D,f)
        self.assertEqual(r,json.loads((D/f'native-fine-transfer-p2-high-azimuth-{DATE}.json').read_bytes()))
        self.assertLess(r['max_observed_q_only_drift'],4e-12)

    def test_signed_ledgers_on_both_full_rules(self):
        for m in (4,6):
            f=[D/f'transfer-p{i}-az34-q{m}-{DATE}.json' for i in (2,227)]
            r=run(D,f,m)
            self.assertEqual(r,json.loads((D/f'native-fine-transfer-two-panel-signed-budget-q{m}-{DATE}.json').read_bytes()))
            self.assertEqual([k['sign_from_bound'] for k in r['per_panel_net']],[1,-1])
            self.assertLess(r['two_panel_inverse']['upper_relative_error_to_exact_signed_value'],1.2e-5)
            self.assertEqual(r['two_panel_net']['sign_from_bound'],-1)

    def test_reject_mutated_node(self):
        f=[D/f'transfer-p{i}-az34-q4-{DATE}.json' for i in (2,227)]
        a=json.loads(f[0].read_bytes())
        a['node_terms'][1]['q_node_coefficients'][0][0]*=1.001
        with TemporaryDirectory() as t:
            b=Path(t)/'wrong.json'
            b.write_text(json.dumps(a))
            with self.assertRaisesRegex(ArithmeticError,'close|disagree'):
                run(D,[b,f[1]],4)


if __name__=='__main__':
    unittest.main()
