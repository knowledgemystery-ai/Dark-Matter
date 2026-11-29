from hashlib import sha256
import gzip,json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestToleratedLiveBox(TestCase):
    def test_archived_profiles_and_recovered_odd_component(self):
        d=Path(__file__).parent/'results'
        r=json.loads((d/'fd-portal-elastic-live-tolerated-2026-11-29.json').read_bytes())
        load=lambda f:json.loads(gzip.decompress((d/f).read_bytes()))
        base=load(r['baseline_file'])
        for n,a in r['results'].items():
            w=d/f'fd-portal-elastic-tolerated-witness-1e{n}-2026-11-29.json'
            self.assertEqual(sha256(w.read_bytes()).hexdigest(),a['witness_sha256'])
            self.assertEqual(json.loads(w.read_bytes())['heat_tolerance'],a['tolerance'])
            m,p=(load(a['scenario_files'][k]) for k in ('minus','plus'))
            for sign,v in ((-.01,m),(.01,p)):
                self.assertEqual(v['witness_strength'],sign)
                self.assertEqual(v['elastic_witness_sha256'],a['witness_sha256'])
                self.assertLess(np.max(abs(np.array(v['energy_closure_relative_to_transferred_heat']))),2.2e-5)
            live=lambda b:np.array(b['finite_at_original_checkpoint'][0]['original_observables'])
            cold=lambda b:np.array(b['frozen_at_original_checkpoint']['original_observables'])
            np.testing.assert_array_equal((live(p)-live(m))/2,a['actual_live_odd'])
            np.testing.assert_array_equal((cold(p)-cold(m))/2,a['actual_frozen_odd'])
            np.testing.assert_array_equal((live(p)-live(m))/2/abs(live(base)-cold(base)),
                                          a['live_odd_over_original_feedback_mag'])
