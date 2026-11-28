from pathlib import Path
import json
import unittest

import numpy as np
from scipy.special import expit

from one_to_two_entropy_event_dissipation import run_state
from one_to_two_entropy_event_trial import model


class EntropyDissipationTest(unittest.TestCase):
    def test_gibbs_and_non_gibbs_interior(self):
        k=model(0)
        p=1/np.expm1(k.avg_q)
        c=expit(-k.avg_q)
        y=np.r_[p,c]
        a=run_state(k,y)
        self.assertLess(abs(a['shell_gradient_rate'])/a['gross_scale'],1e-24)
        y[:k.nq]*=2
        self.assertLess(run_state(k,y)['original_forward_reverse_rate'],0)
        y[0]=0
        with self.assertRaises(ValueError):run_state(k,y)

    def test_archived_24_state_reclosure(self):
        d='2026-11-28'
        p=Path(__file__).parent/'results'/f'one-to-two-entropy-event-dissipation-{d}.json'
        v=json.loads(p.read_bytes())
        self.assertEqual(len(v['states']),24)
        self.assertLess(max(a['relative_gross_reclosure'] for a in v['states']),5e-16)
