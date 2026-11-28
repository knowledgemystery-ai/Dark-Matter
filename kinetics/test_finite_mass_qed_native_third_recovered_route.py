import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from finite_mass_qed_native_third_recovered_route import BRANCH, FINE_AUDIT, proof


class ExplicitRoute(unittest.TestCase):
    def test_rejects_changed_fine_benchmark(self):
        with TemporaryDirectory() as d:
            p=Path(d)/'bad.json'
            p.write_text('{}')
            with self.assertRaisesRegex(ArithmeticError,'Exact archived'):
                proof(Path(d),p,[])

    def test_scoped_admission_not_early_evidence(self):
        p=Path(__file__).parent/'results'/'native-third-explicit-recovered-admission-2026-11-28.json'
        t=json.loads(p.read_bytes())
        self.assertEqual(t['branch'],BRANCH)
        self.assertEqual(t['new_fine_reclosure_sha256'],FINE_AUDIT)
        a=t['legacy_recipe']
        self.assertEqual(a['sign_layout'],[223,113])
        self.assertEqual(a['observed_outer_meshes'],[[4,8,8],[6,12,12]])
        ids=[j for s in a['groups'] for j in s['panels']]
        self.assertEqual(sorted(ids),list(range(336)))
