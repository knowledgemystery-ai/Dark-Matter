import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from early_pole_native_d8_planned_upper_real import save
from early_pole_native_d8_upper_checkpoint_pack import expected_paths,pack,unpack


class UpperArchive(unittest.TestCase):
    def test_full_exact_byte_roundtrip_and_corruption(self):
        with TemporaryDirectory() as tmp:
            base=Path(tmp)
            source=base/'source'; source.mkdir()
            e=expected_paths(2)
            for n in e:
                _,j,i=n[:-5].split('-')
                save(source/n,dict(contract=dict(panel=int(j),node=int(i),mesh=[8,10,16,24],plan='held example'),
                                   angle=[2.,1.,1.]))
            out=base/'mesh2.jsonl.gz'
            self.assertEqual(pack(source,out,2),unpack(out,base/'unpacked',2))
            for j in e:
                self.assertEqual((source/j).read_bytes(),(base/'unpacked'/j).read_bytes())
            p=source/e[0]
            bad=json.loads(p.read_bytes())
            bad['record']['angle'][0]=3.
            p.write_text(json.dumps(bad)+'\n')
            with self.assertRaisesRegex(ArithmeticError,'Unexpected'):
                pack(source,base/'bad.gz',2)
            p.unlink()
            with self.assertRaisesRegex(ArithmeticError,'nodes are required'):
                pack(source,base/'partial.gz',2)
