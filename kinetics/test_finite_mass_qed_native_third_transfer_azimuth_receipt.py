from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest

from finite_mass_qed_native_third_transfer_azimuth_canary import data
from finite_mass_qed_native_third_transfer_azimuth_receipt import run

D=Path(__file__).parent/'results'
P=D/'third-transfer-bridge-0.jsonl.gz'


class TestThirdNativeCanary(unittest.TestCase):
    def test_two_exact_sign_controls(self):
        got=run(P,D)
        expected=json.loads((D/'native-third-transfer-three-azimuth-two-sign-receipt-2026-11-28.json').read_bytes())
        self.assertEqual(got,expected)
        self.assertEqual([a['panel'] for a in got['both_sign_canaries']],[3,329])
        self.assertEqual([a['scalar_transfer_sign'] for a in got['both_sign_canaries']],[-1,1])

    def test_geometry_counts_not_fine(self):
        r,_=data(P)
        self.assertEqual(r['two_sign_panel_counts'],[223,113])
        self.assertLess(r['azimuth_denominator_ratio_bound'],.668)

    def test_no_partial_or_substitute_archive(self):
        with TemporaryDirectory() as d:
            p=Path(d)/'wrong.jsonl'
            p.write_bytes(b'{}\n')
            with self.assertRaisesRegex(ArithmeticError,'exact coarse third archive'):
                data(p)


if __name__=='__main__':
    unittest.main()
