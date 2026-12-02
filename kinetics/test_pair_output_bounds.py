"""Narrow admission regression: existing producer bracket order and zero-count moment."""
import copy
import unittest
from unittest.mock import patch

import finite_cooling_pair_mixture_audit_reference as audit
import test_pair_source_admission as fixtures
from test_pair_source_admission import STREAM


class OutputBoundsTests(unittest.TestCase):
    setUp=fixtures.SourceAdmissionTests.setUp
    run_case=fixtures.SourceAdmissionTests.run_case

    def test_zero_count_positive_moment(self):
        x,y=copy.deepcopy(self.a),copy.deepcopy(self.b)
        s=y['episodes'][0]['modes'][1]['new_scalar_recoil_shape']
        s['count_fraction_by_epoch']=[[0.,.2,.025],[.5,.25,.025]]
        with patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=STREAM) as stream:
            with self.assertRaises(ValueError): self.run_case(x,y)
            stream.assert_not_called()

    def test_invalid_stream_output(self):
        cases=[dict(mean_Mpc=[.7164728016772158,.14260251544393132],global_Jensen_upper_Mpc=.45425676257949793),
               dict(mean_Mpc=[.1,.5],global_Jensen_upper_Mpc=.4),
               dict(mean_Mpc=[-.1,.2]),dict(mean_Mpc=[.1,float('nan')]),
               dict(mean_Mpc=[.1,.2],global_Jensen_upper_Mpc=float('inf')),
               dict(mean_Mpc=[.2]),dict(global_Jensen_upper_Mpc=[.4])]
        for update in cases:
            stream_result=dict(STREAM,**update)
            with self.subTest(update=update),patch.object(audit,'Background'),patch.object(audit,'stream_bounds',return_value=stream_result):
                with self.assertRaises(ValueError): self.run_case(self.a,self.b)
