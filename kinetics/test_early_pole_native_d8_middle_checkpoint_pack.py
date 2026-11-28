from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from early_pole_native_d8_middle_checkpoint_pack import expected_paths,pack,unpack
from early_pole_native_d8_planned_upper_real import save


class MiddlePack(unittest.TestCase):
    def test_exact_scoped_complete_bundle_and_no_extra_records(self):
        with TemporaryDirectory() as d:
            q=Path(d)
            source=q/'source';source.mkdir()
            for n in expected_paths(1):
                _,j,i=n[:-5].split('-')
                save(source/n,dict(contract=dict(panel=int(j),node=int(i),mesh=[4,6,10,18],
                     exact_scope='D8-middle-weighted-only'),angle=[3.,1.,2.]))
            a=q/'m1.jsonl.gz'; target=q/'restored'
            self.assertEqual(pack(source,a,1),unpack(a,target,1))
            self.assertEqual(len(list(target.iterdir())),208)
            self.assertTrue(all(p.read_bytes()==(target/p.name).read_bytes() for p in source.iterdir()))
            (source/'upper-157-00.json').write_text('{}\n')
            with self.assertRaisesRegex(ArithmeticError,'planned mesh nodes'):
                pack(source,q/'unexpected.gz',1)
