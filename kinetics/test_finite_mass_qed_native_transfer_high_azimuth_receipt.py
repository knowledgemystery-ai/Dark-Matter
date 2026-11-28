import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_transfer_high_azimuth_receipt import run

D=Path(__file__).parent/'results'
P=[D/f'transfer-p227-az34-q{n}-2026-11-28.json' for n in (4,6)]


class TestNativeHighAzimuthPanel(unittest.TestCase):
    def test_stored_exact_comparison(self):
        x=run(D,P)
        expect=json.loads((D/'native-fine-transfer-p227-high-azimuth-2026-11-28.json').read_bytes())
        self.assertEqual(x,expect)
        self.assertTrue(x['passes_3e_minus_5_q_only'])
        self.assertLess(x['max_observed_q_only_drift'],1.9e-10)
        self.assertGreater(x['azimuth_34_minus_18_same_q4_charged'][1],7e-6)

    def test_q_node_receipt_integrity(self):
        with TemporaryDirectory() as td:
            bad=Path(td)/'changed.json'
            p=json.loads(P[0].read_bytes())
            p['node_terms'][0]['q_weight']*=.99
            bad.write_text(json.dumps(p))
            with self.assertRaisesRegex(ArithmeticError,'scalar-q'):
                run(D,[bad,P[1]])

    def test_missing_refinement(self):
        with self.assertRaisesRegex(ArithmeticError,'Both original'):
            run(D,P[:1])


if __name__=='__main__':
    unittest.main()
