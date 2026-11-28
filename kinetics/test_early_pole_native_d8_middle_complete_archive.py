import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from early_pole_native_d8_middle_checkpoint_pack import unpack
from early_pole_native_d8_middle_weighted_run import finish

D=Path(__file__).parent/'results'
DATE='2026-11-28'


class TestD8MiddleComplete(unittest.TestCase):
    def test_full_archives_and_original_receipt(self):
        p=D/f'early-pole-native-d8-middle-weighted-only-{DATE}.json'
        raw=p.read_bytes() if p.exists() else gzip.decompress(p.with_suffix('.json.gz').read_bytes())
        x=json.loads(raw)
        self.assertEqual(x['q'],[5e-6,8e-6])
        self.assertEqual(x['exact_retained_ids'],list(range(69,121)))
        self.assertLessEqual(x['maximum_D8_observed_paired_component_spread'],6e-5)
        with TemporaryDirectory() as d:
            s=Path(d)
            for i,n in ((1,208),(2,416)):
                source=D/f'fine-d8-middle-weighted-node-ledger-mesh{i}-{DATE}.jsonl.gz'
                if not source.exists():
                    files=sorted(D.glob(source.name+'.part.*'))
                    self.assertGreater(len(files),1)
                    source=s/f'mesh{i}.jsonl.gz'
                    source.write_bytes(b''.join(x.read_bytes() for x in files))
                t=unpack(source,s/f'mesh{i}',i)
                self.assertEqual(t['records'],n)
            self.assertEqual(finish(D,s),x)


if __name__=='__main__':
    unittest.main()
