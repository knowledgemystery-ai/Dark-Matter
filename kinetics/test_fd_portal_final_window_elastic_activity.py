"""Check physical event-moment normalization and unchanged default/tangent API."""
import json
from pathlib import Path
import unittest

from boost_axis_elastic_heat_reference import integrate,leptons
from fd_portal_final_window_elastic_activity import CORE,EOS

DATA=Path(__file__).parent/'results'


class PortalElasticEventActivity(unittest.TestCase):
    def test_same_heat_and_positive_event_moments(self):
        for T,D,e in ((.04,.03,.1),(.04,.04,0.),(.04,.05,-.2)):
            for m in leptons:
                heat,ev=integrate(T,D,e,m,n=22,cut=35.,return_event_moments=True)
                self.assertEqual(heat,integrate(T,D,e,m,n=22,cut=35.))
                self.assertGreater(ev[0],0.)
                self.assertGreater(ev[2],0.)
                self.assertLessEqual(ev[1]**2,(1+2e-14)*ev[0]*ev[2])
                self.assertLess(abs(ev[1]-heat),2e-12*(ev[0]*ev[2])**.5)
        with self.assertRaises(ValueError):
            integrate(.04,.04,0.,leptons[0],linear=True,return_event_moments=True)

    def test_full_finite_event_receipt(self):
        z=json.loads((DATA/'fd-portal-final-window-elastic-activity-2026-11-29.json').read_bytes())
        self.assertEqual((z['exact_history_core_sha256'],z['eos_sha256']),(CORE,EOS))
        self.assertLess(z['time_panel_difference'],2e-7)
        v=z['integrated_events_per_instantaneous_mean_dark_particle']
        self.assertGreater(v,2.7e-4)
        self.assertLess(v,2.8e-4)
        for a in z['rows']:
            self.assertLess(a['order_error'],5e-5)
            self.assertLess(abs(a['mean_energy_transfer_per_event']),a['rms_energy_transfer_per_event'])
            self.assertAlmostEqual(sum(a['event_share_by_flavor']),1.,places=14)
