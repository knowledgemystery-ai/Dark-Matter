from hashlib import sha256
import gzip,json
from pathlib import Path
from unittest import TestCase
import numpy as np


class TestContactProfiles(TestCase):
    def test_saved_contrast_and_energy(self):
        p=Path(__file__).parent/'results'
        r=json.loads((p/'fd-portal-contact-comparison-2026-11-29.json').read_bytes())
        live=lambda a:np.asarray(a['finite_at_original_checkpoint'][0]['original_observables'])
        for n,t in r['cases'].items():
            b=json.loads(gzip.decompress((p/t['reference_file']).read_bytes()))
            for key,x in t['experiments'].items():
                raw=gzip.decompress((p/x['file']).read_bytes())
                self.assertEqual(sha256(raw).hexdigest(),x['raw_sha256'])
                a=json.loads(raw)
                self.assertEqual(a['contact_mode'],key)
                self.assertEqual(a['radial'],int(n))
                self.assertLess(np.max(np.abs(a['energy_closure_relative_to_transferred_heat'])),2.2e-5)
                np.testing.assert_array_equal((live(a)-live(b))/live(b),x['moments']['original']['live_delta_over_live'])
                if key=='both':
                    self.assertLess(x['moments']['original']['live_delta_over_abs_original_feedback'][-1],-10.)
