import json
from pathlib import Path
import unittest

from early_pole_native_d8_central_mean_q import audited_direct, linear, run, support

D=Path(__file__).parent/'results'
DATE='2026-11-28'


class TestCentralMean(unittest.TestCase):
    def test_signed_interval(self):
        self.assertEqual(linear([[1,2],[3,4]],[-1,2]),[4,7])

    def test_no_missing_support(self):
        with self.assertRaisesRegex(ArithmeticError,'Complete exact central'):
            support([{'bounds':[3e-6,3.9e-6]},{'bounds':[4e-6,5e-6]}],2)

    def test_no_single_archive(self):
        with self.assertRaisesRegex(ArithmeticError,'Two ordered'):
            audited_direct(D,[Path('bad.json')])

    def test_archived_refinement_and_moment_only(self):
        files=sorted(D.glob(f'early-pole-native-d2-central-direct-q-mesh*-{DATE}.json'))
        for tag,paths,sign in [('moment-only',[],0),('direct-refinement',files,1)]:
            want=json.loads((D/f'early-pole-native-d8-central-mean-q-{tag}-{DATE}.json').read_bytes())
            got=json.loads(json.dumps(run(D,paths),allow_nan=False))
            self.assertEqual(got,want)
            self.assertEqual([c['second_smaller_sign'] for g in got['both_mesh_hull'] for c in g],[sign]*4)


if __name__=='__main__':
    unittest.main()
