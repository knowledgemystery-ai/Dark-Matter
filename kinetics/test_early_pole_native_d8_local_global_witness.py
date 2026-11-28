from fractions import Fraction as F
import json
from pathlib import Path
import unittest

from early_pole_native_d8_local_global_witness import check_signature, run


class LocalGlobalWitness(unittest.TestCase):
    def test_neutral_boundaries_are_not_reported_as_reversals(self):
        one = dict(level=8, q=[0.1, 0.2], moment=0, held_sign=-1, neutrality_exact=['2','3'])
        for n in [F(2), F(3)]:
            self.assertEqual(check_signature(n,[one]), ([], [one]))
        self.assertEqual(check_signature(F(4),[one]), ([one], []))

    def test_receipts_and_reversal_counts(self):
        path = Path(__file__).parent / 'results'
        def get(name):
            return path / f'early-pole-native-d8-{name}-2026-11-28.json'
        r = run(get('full-held-corridor'), get('all-bands-corridor'))
        self.assertEqual(r, json.loads(get('local-global-witness').read_bytes()))
        self.assertEqual([x['occupation_factor'] for x in r['witnesses']], ['93/100','26/25'])
        for x in r['witnesses']:
            self.assertEqual((x['reversed_subband_row_count'], x['unchanged_whole_row_count']), (6, 7))
            self.assertEqual({r['level'] for r in x['reversed_subband_rows']}, {4, 8})
