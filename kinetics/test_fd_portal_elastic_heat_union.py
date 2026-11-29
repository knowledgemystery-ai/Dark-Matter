import json
from io import BytesIO
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestHeatUnion(TestCase):
    def test_saved_physical_rows_for_both_original_and_refitted_witnesses(self):
        p=Path(__file__).parent/'results'
        a=json.loads((p/'fd-portal-elastic-combined-heat-2026-11-29.json').read_bytes())
        grid={}
        for k,s in a['numeric_tapes'].items():
            b=b''.join((p/x).read_bytes() for x in s['parts'])
            self.assertEqual(sha256(b).hexdigest(),s['sha256'])
            with np.load(BytesIO(b),allow_pickle=False) as n:
                grid[k]={j:n[j] for j in n.files}
        q=grid['collocation']['chart_locations']
        t=grid['midpoint']['chart_locations']
        np.testing.assert_allclose(t,(q[:-1]+q[1:])/2,rtol=0,atol=1e-13)
        old=('fd-portal-elastic-refined-local-witness-2026-11-29.json',
             'fd-portal-elastic-bilinear-live-witness-2026-11-29.json')
        new=('fd-portal-elastic-refined-union-witness-2026-11-29.json',
             'fd-portal-elastic-bilinear-union-witness-2026-11-29.json')
        for i,key in enumerate(('hard','bilinear')):
            s=a['results']['union_fit']['results'][i]
            u=json.loads((p/old[i]).read_bytes())
            v=json.loads((p/new[i]).read_bytes())
            np.testing.assert_allclose(.01*(grid['midpoint'][key]@u['witness']),
              np.asarray(a['results']['first_holdout']['relative_heat_trace'])[:,i],rtol=0,atol=1e-14)
            np.testing.assert_array_equal(v['witness'],s['local_result']['witness'])
            for g in grid.values():
                self.assertLess(np.max(np.abs(.01*g[key]@v['witness'])),1e-10)
            self.assertLess(a['results']['union_holdout']['maximum_absolute_fraction'][i],
                            a['results']['first_holdout']['maximum_absolute_fraction'][i])
