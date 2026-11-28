import gzip
import json
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_transfer_rejection import run

D = Path(__file__).parent/'results'
REF = D/'finite-mass-qed-fixed-pole-cold-scalar-band-2026-11-28.json'


class TestFineTransferRejection(unittest.TestCase):
    def test_exact_frozen_rejection(self):
        saved = json.loads((D/'finite-mass-qed-native-fine-transfer-rejection-2026-11-28.json').read_text())
        actual = run(D, REF)
        self.assertEqual(json.loads(json.dumps(actual)), saved)
        self.assertEqual(actual['transfer_sign_panel_counts'], [154, 80])
        self.assertGreater(actual['charged_relative_drift_by_sign'][0][1], actual['original_limit'])
        self.assertGreater(actual['charged_relative_drift_by_sign'][1][1], actual['original_limit'])

    def test_partial_mesh_is_not_a_rejection_witness(self):
        with TemporaryDirectory() as td:
            p = Path(td)
            names = [f'fine-transfer-bridge-{i}.jsonl.gz' for i in range(2)]
            copyfile(D/names[0], p/names[0])
            rows = gzip.decompress((D/names[1]).read_bytes()).splitlines(keepends=True)
            (p/names[1]).write_bytes(gzip.compress(b''.join(rows[:-1]), mtime=0))
            with self.assertRaisesRegex(ArithmeticError, 'incomplete raw file'):
                run(p, REF)


if __name__ == '__main__':
    unittest.main()
