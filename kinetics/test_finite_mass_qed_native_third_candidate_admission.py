import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_third_candidate_admission import run,source

D=Path(__file__).parent/'results'


class TestThirdPreparation(unittest.TestCase):
    def test_four_controls_two_exact_signs_and_all_geometry(self):
        s=source(D)
        self.assertEqual(s['sign_layout'],[223,113])
        self.assertEqual(len(s['four_control_hashes']),4)
        self.assertEqual(sorted(x for r in s['groups'] for x in r['panels']),list(range(336)))

    def test_rejected_fine_never_starts_third(self):
        with TemporaryDirectory() as t:
            a=Path(t)
            x=a/'rejected.json'
            x.write_text(json.dumps(dict(accepted_candidate_pair=False)))
            with self.assertRaisesRegex(ArithmeticError,'incomplete or rejected'):
                run(a,a,x,[a,a])


if __name__=='__main__':
    unittest.main()
