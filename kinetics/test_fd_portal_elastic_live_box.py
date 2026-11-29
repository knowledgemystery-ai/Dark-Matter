import gzip,json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
import numpy as np
from fd_portal_make_elastic_witness import build


class TestLiveBox(TestCase):
    def test_witness_and_archived_profiles(self):
        root=Path(__file__).parent/'results'
        s=json.loads((root/'fd-portal-nonthermal-elastic-live-box-2026-11-29.json').read_bytes())
        tape=root/'fd-portal-nonthermal-elastic-64-panel-tape-2026-11-29.json.gz'
        with TemporaryDirectory() as tmp:
            t=Path(tmp)/'source.json'
            t.write_bytes(gzip.decompress(tape.read_bytes()))
            self.assertEqual(build(t),json.loads((root/s['witness_name']).read_bytes()))
        cases={k:json.loads(gzip.decompress((root/f).read_bytes())) for k,f in s['source_files'].items()}
        for a in cases.values():
            self.assertLess(np.max(abs(np.asarray(a['energy_closure_relative_to_transferred_heat']))),2.2e-5)
        get=lambda a:np.asarray(a['finite_at_original_checkpoint'][0]['original_observables'])
        odd=(get(cases['p'])-get(cases['m']))/2
        np.testing.assert_array_equal(odd,s['live_odd_at_10p7'])
        self.assertTrue(2.52<s['live_odd_vs_prior_finite_feedback_magnitude'][-1]<2.54)
