from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest
from finite_mass_qed_native_fine_archive_reclosure import grow


class RecoveryCheck(unittest.TestCase):
    def test_rejects_altered_old_summary(self):
        with TemporaryDirectory() as d:
            p=Path(d)/'bad.json'
            p.write_text('{}')
            with self.assertRaisesRegex(ArithmeticError,'Exact archived'):
                grow(Path(d),Path(d),p,[])

    def test_static_receipt_uses_exact_paired_limit(self):
        p=Path(__file__).parent/'results'/'native-fine-N34-recovery-reclosure-2026-11-28.json'
        a=json.loads(p.read_bytes())
        self.assertEqual([r['records'] for r in a['archived_meshes']],[234,234])
        self.assertEqual(a['original_gate'],3e-5)
        self.assertLess(max(a['paired_reproduced_maxima'].values()),3e-11)
