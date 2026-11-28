import gzip
import json
from pathlib import Path
import unittest

from finite_mass_qed_native_third_transfer_azimuth_canary import RAW_SHA
from finite_mass_qed_native_third_transfer_geometry_workplan import balanced

D=Path(__file__).parent/'results'


class TestThirdGeometryPlan(unittest.TestCase):
    def test_exact_archive_receipt_and_balancing(self):
        raw=gzip.decompress((D/'native-third-transfer-geometry-workplan-2026-11-28.json.gz').read_bytes())
        r=json.loads(raw)
        self.assertEqual(r['raw_archive_sha256'],RAW_SHA)
        p=r['panel_work_proxies']
        self.assertEqual([x['panel'] for x in p],list(range(336)))
        j=balanced([(a['panel'],a['work_proxy']) for a in p],4)
        self.assertEqual(j,r['matched_geometry_shards'])
        self.assertEqual([len(x['panels']) for x in j],[84]*4)
        w=[x['estimated_proxy'] for x in j]
        self.assertEqual(sum(w),sum(r['static_similar_panel_count_proxy']))
        self.assertLess(max(w)/min(w),1.001)
        self.assertLess(max(w)/max(r['static_similar_panel_count_proxy']),.69)

    def test_blocks_duplicate_panel(self):
        with self.assertRaisesRegex(ArithmeticError,'Unique'):
            balanced([(3,6),(3,4)],2)


if __name__=='__main__':
    unittest.main()
