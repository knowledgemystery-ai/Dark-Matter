import gzip,json
from hashlib import sha256
from pathlib import Path
from unittest import TestCase
import numpy as np
from fd_portal_width_support_bound import run


class TestMediatorProfilesAndWidth(TestCase):
    def test_support_width_and_archived_mass_signs(self):
        p=Path(__file__).parent/'results'
        w=json.loads((p/'fd-portal-width-support-bound-2026-11-29.json').read_bytes())
        x=run(p/'fd-portal-nonthermal-endpoint-profile-512-32-2026-11-29.json.gz',
            p/'fd-portal-nonthermal-extra-collision-panels-2026-11-29.json')
        self.assertEqual(x,w)
        a=np.linspace(0,x['max_s_over_mass_squared'],257)
        z=(x['reference_width_GeV']/x['mediator_mass_GeV'])**2
        s=(1-a)**2
        for r in x['results']:
            u=r['width_scale']**2
            direct=(1+u*z)*(s+z)/((s+u*z)*(1+z))-1
            self.assertLessEqual(np.max(np.abs(direct)),r['pointwise_rate_ratio_error_bound']+5e-16)
        data=json.loads((p/'fd-portal-contact-matched-mass-2026-11-29.json').read_bytes())
        for run_data in data['cases'].values():
            v=json.loads(gzip.decompress((p/run_data['reference_file']).read_bytes()))
            g=lambda j:np.asarray(j['finite_at_original_checkpoint'][0]['original_observables'])
            for k,t in run_data['cases'].items():
                raw=gzip.decompress((p/t['file']).read_bytes())
                self.assertEqual(sha256(raw).hexdigest(),t['sha256_raw'])
                a=json.loads(raw)
                self.assertLess(np.max(np.abs(a['energy_closure_relative_to_transferred_heat'])),2.2e-5)
                np.testing.assert_array_equal((g(a)-g(v))/g(v),t['live_delta_over_live'])
                self.assertGreater(t['live_delta_over_live'][-1]*(1 if k=='minus' else -1),0.)
