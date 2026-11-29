from hashlib import sha256
import gzip,json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestRefinedBasis(TestCase):
    def test_raw_child_bins_lift_parents_and_hold_physical_rows(self):
        p=Path(__file__).parent/'results'
        r=json.loads((p/'fd-portal-elastic-refined-basis-2026-11-29.json').read_bytes())
        for n,t in r['tape'].items():
            z=gzip.decompress(b''.join((p/f).read_bytes() for f in t['parts']))
            self.assertEqual(sha256(z).hexdigest(),t['uncompressed_sha256'])
            c=json.loads(gzip.decompress((p/t['prior_tape']).read_bytes()))
            a=json.loads(z)
            S=np.asarray(a['integrated'])
            H=np.asarray(a['heat'])
            H/=abs(H).sum(axis=1)[:,None]
            F=r['cases'][n]['refined']['time_local']
            x=np.asarray(F['witness'])
            self.assertTrue(np.all(abs(x)<=1))
            self.assertLess(np.max(abs(.01*(H@x))),4e-12)
            self.assertAlmostEqual(.01*(x@S[:,5])/S[:,5].sum(),F['shift_over_warm_for_one_percent'])
            k=len(c['edges'])-1
            v,u,w=np.indices((3,2*k,2*k))
            par=(v*k*k+np.minimum(u//2,w//2)*k+np.maximum(u//2,w//2)).ravel()
            lifted=np.array(c['cases']['time_local']['witness'])[par]
            self.assertLess(np.max(abs(.01*(H@lifted))),1e-10)
            self.assertGreater(F['shift_over_warm_for_one_percent'],.01*(lifted@S[:,5])/S[:,5].sum())
