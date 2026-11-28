import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_transfer_axis_receipt import run

D=Path(__file__).parent/'results'
P=D/'native-fine-transfer-axis-probe-2026-11-28.json'


class TestCompleteReceipt(unittest.TestCase):
    def test_exact_signed_pair(self):
        z=run(D,D)
        self.assertEqual(json.loads(json.dumps(z)),json.loads(P.read_bytes()))
        self.assertEqual([r['transfer_sign'] for r in z['results']],[-1,1])
        self.assertEqual(len(z['receipt_hashes']),16)
        self.assertEqual(z['results'][1]['largest_local_inverse_axis'],'azimuth')
        a=z['coarse_azimuth_counterfactual'][1]
        self.assertLess(abs(a['residual_other_axis_change_at_coarse_azimuth'][1]),5e-8)
        self.assertGreater(abs(a['azimuth_coarse_minus_medium_with_other_axes_fixed'][1]),1e-3)

    def test_no_missing_cut_rows(self):
        with TemporaryDirectory() as d, self.assertRaises(FileNotFoundError):
            run(D,Path(d))


if __name__=='__main__':
    unittest.main()
