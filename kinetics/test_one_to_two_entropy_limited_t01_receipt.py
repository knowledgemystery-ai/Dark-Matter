from pathlib import Path
import json
import unittest


class LimitedClock01(unittest.TestCase):
    def test_time_halving_does_not_remove_grid_spread(self):
        p=Path(__file__).parent/'results'/'one-to-two-entropy-limited-t01-2026-11-28.json'
        x=json.loads(p.read_bytes())
        self.assertEqual((x['time'],x['seed']),(.01,.99))
        self.assertEqual([y['grid'] for y in x['by_grid']],[0,1,2])
        self.assertGreater(x['old_max_over_min'],50)
        self.assertGreater(x['new_max_over_min'],7)
        for v in x['by_grid']:
            self.assertLess(v['relative_time_step_number_change'],8e-6)
        m=x['by_grid'][-1]
        self.assertLess(abs(m['new_over_old_generated']-1),.002)
