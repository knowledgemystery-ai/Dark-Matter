from hashlib import sha256
import gzip,json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestRefinedLiveWitness(TestCase):
    def test_checks_and_centered_responses_close(self):
        p=Path(__file__).parent/'results'
        d=json.loads((p/'fd-portal-elastic-refined-local-live-2026-11-29.json').read_bytes())
        w=(p/'fd-portal-elastic-refined-local-witness-2026-11-29.json').read_bytes()
        self.assertEqual(sha256(w).hexdigest(),d['witness_sha256'])
        self.assertEqual(len(json.loads(w)['edges']),25)
        load=lambda x:json.loads(gzip.decompress((p/x).read_bytes()))
        for n,s in d['cases'].items():
            bas=load(s['reference'])
            m,l=(load(s['files'][k]) for k in ('minus','plus'))
            for a,sign in ((m,-.01),(l,.01)):
                self.assertEqual(a['witness_strength'],sign)
                self.assertEqual(a['elastic_witness_sha256'],d['witness_sha256'])
                self.assertLess(max(abs(np.array(a['energy_closure_relative_to_transferred_heat'][0]))),2.2e-5)
            live=lambda a:np.asarray(a['finite_at_original_checkpoint'][0]['original_observables'])
            zero=lambda a:np.asarray(a['frozen_at_original_checkpoint']['original_observables'])
            odd=(live(l)-live(m))/2
            np.testing.assert_array_equal(odd,s['live_odd'])
            np.testing.assert_array_equal(odd/abs(live(bas)-zero(bas)),s['live_over_old_feedback'])
            self.assertGreater(s['live_over_old_feedback'][-1],1.1)
