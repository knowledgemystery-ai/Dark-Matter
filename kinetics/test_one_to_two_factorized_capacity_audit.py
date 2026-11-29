"""Guard single-step and accumulated deterministic equivalence separately."""
import json
from pathlib import Path
import unittest


class StageFactoring(unittest.TestCase):
    def test_capacity_limited_fixture_and_multistep_conservation(self):
        p=Path(__file__).parent/'results'/'one-to-two-factorized-capacity-audit-2026-11-29.json'
        objects=json.loads(p.read_bytes())['assertions']
        for family in ('qE2','split240'):
            rows=[x for x in objects if x['family']==family]
            deltas=[r for r in rows if 'continuation_steps' in r]
            self.assertEqual([x['continuation_steps'] for x in deltas],[384,384])
            self.assertTrue(all(min(x['relative_generated_increment_difference'],x['relative_max_occupation_difference'])>=0 for x in deltas))
            self.assertTrue(all(max(x['relative_generated_increment_difference'],x['relative_max_occupation_difference'])<1e-10 for x in deltas))
            heavy=next(x for x in rows if x.get('fixture')=='mixed_capacity_heavy')
            self.assertGreater(heavy['limiter_activity'],.99)
            self.assertLess(heavy['relative_difference'],1e-10)
