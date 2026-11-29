import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestTimeLocalBox(TestCase):
    def test_archived_witnesses_and_held_out_samples(self):
        p=Path(__file__).parent/'results'
        r=json.loads((p/'fd-portal-elastic-time-local-summary-2026-11-29.json').read_bytes())
        tapes={}
        for n,t in r['tapes'].items():
            raw=gzip.decompress((p/t['path']).read_bytes())
            self.assertEqual(sha256(raw).hexdigest(),t['uncompressed_sha256'])
            tapes[n]=json.loads(raw)
            A=np.asarray(tapes[n]['local_normalized_heat'])
            self.assertEqual(len(A),int(n)+1)
            x=np.asarray(tapes[n]['cases']['time_local']['witness'])
            self.assertTrue(np.all(abs(x)<=1))
            self.assertLess(np.max(abs(.01*A@x)),1e-10)
        ref=np.asarray(tapes['128']['local_normalized_heat'])
        for n,t in r['off_grid_against_128'].items():
            mask=np.arange(129)%(128//int(n))==0
            z=.01*(ref@tapes[n]['cases']['time_local']['witness'])
            self.assertAlmostEqual(np.max(abs(z[~mask])),t['off_grid'],places=13)
        for v in r['nonzero_heat_tolerances_128']['results']:
            self.assertLessEqual(np.max(abs(.01*(ref@v['witness']))),v['heat_tolerance']+1e-14)
