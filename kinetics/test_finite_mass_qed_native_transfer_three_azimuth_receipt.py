import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from finite_mass_qed_native_transfer_three_azimuth_checkpoint import plan
from finite_mass_qed_native_transfer_three_azimuth_receipt import summarize

D=Path(__file__).parent/'results'


class TestNativeThreeAzimuth(unittest.TestCase):
    def test_complete_audited_canaries(self):
        x=summarize(D,D,True)
        self.assertEqual(x,json.loads((D/'native-fine-transfer-three-azimuth-six-canaries-2026-11-28.json').read_bytes()))
        self.assertEqual([t['panel'] for t in x['comparisons']],[2,227,0,153,154,233])
        self.assertLess(max(z['gross_relative_max'] for z in x['comparisons']),3e-10)

    def test_shards_are_disjoint_and_gapless(self):
        p=plan(D,D,2,8)
        self.assertEqual([n for r in p['deterministic_disjoint_shards']
                          for n in range(r['start'],r['stop_exclusive'])],list(range(234)))
        self.assertEqual(p['outer_rule'],(6,12,12))
        self.assertEqual(p['effective_azimuth'],34)

    def test_missing_edges_block_candidate_plan(self):
        with TemporaryDirectory() as d, self.assertRaises(FileNotFoundError):
            plan(D,Path(d),2,8)


if __name__=='__main__':
    unittest.main()
