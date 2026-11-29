import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestInterleavedLiveWitness(TestCase):
    def test_exact_profiles(self):
        p=Path(__file__).parent/'results'
        r=json.loads((p/'fd-portal-elastic-bilinear-union-live-2026-11-29.json').read_bytes())
        w=(p/'fd-portal-elastic-bilinear-union-witness-2026-11-29.json').read_bytes()
        self.assertEqual(sha256(w).hexdigest(),r['witness_sha256'])
        self.assertEqual(json.loads(w)['heat_samples'],257)
        load=lambda x:json.loads(gzip.decompress((p/x).read_bytes()))
        live=lambda a:np.asarray(a['finite_at_original_checkpoint'][0]['original_observables'])
        cold=lambda a:np.asarray(a['frozen_at_original_checkpoint']['original_observables'])
        for a in r['cases'].values():
            ref=load(a['reference'])
            m,l=(load(a['files'][k]) for k in ('minus','plus'))
            for y in (m,l):
                self.assertEqual(y['elastic_witness_basis'],'bilinear')
                self.assertEqual(y['elastic_witness_sha256'],r['witness_sha256'])
                self.assertLess(np.max(np.abs(y['energy_closure_relative_to_transferred_heat'])),2.2e-5)
            np.testing.assert_array_equal((live(l)-live(m))/2,a['live_odd'])
            np.testing.assert_array_equal((live(l)-live(m))/2/abs(live(ref)-cold(ref)),
                                          a['live_over_old_feedback'])
