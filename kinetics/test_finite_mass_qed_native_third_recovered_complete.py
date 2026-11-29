"""Verify archived recovered third-azimuth receipt and every panel's provenance."""
from hashlib import sha256
import json
from pathlib import Path
import tarfile
import unittest

RESULTS = Path(__file__).with_name('results')
DATE = '2026-11-28'
PREFIX = 'recovered-native-third-N34'
ARCHIVES = (
    'e9bcae86e5e8f60a20b37f4d366e7bdfe651add8c6a657e8549044b29d5c5674',
    'cffa2406a0866cc188a87328836082caa2fb30af4ba64bfd791e1c0df2a67b9a',
)


class NativeThirdRecoveredComplete(unittest.TestCase):
    def test_full_signed_receipt(self):
        data = (RESULTS / f'{PREFIX}-complete-{DATE}.json').read_bytes()
        self.assertEqual(sha256(data).hexdigest(),
                         'e424c32517f8a1edb5bf9b0b75fa69785cf56e496aba6ae70949b5be55a3d4ff')
        r = json.loads(data)
        self.assertEqual(r['branch'], 'third-N34-explicit-recovered-admission')
        self.assertEqual(r['full_panels'], 336)
        self.assertEqual(r['total_sign_partitions'], [223, 113])
        self.assertEqual(r['original_gate'], 3e-5)
        self.assertTrue(r['passed'])
        for field in ('max_relative_moments', 'max_relative_charge', 'max_relative_signed_charge'):
            self.assertGreaterEqual(r[field], 0.)
            self.assertLess(r[field], r['original_gate'])

    def test_all_candidate_members_match_receipt(self):
        r = json.loads((RESULTS / f'{PREFIX}-complete-{DATE}.json').read_bytes())
        for i, expected_sha in enumerate(ARCHIVES, start=1):
            path = RESULTS / f'{PREFIX}-mesh{i}-{DATE}.tar.gz'
            self.assertEqual(sha256(path.read_bytes()).hexdigest(), expected_sha)
            roster = r['raw_row_sha256'][i-1]
            names = [f'recovered-third-candidate-{i}-{j:03}.json' for j in range(336)]
            self.assertEqual(set(roster), set(names))
            with tarfile.open(path, 'r:gz') as z:
                members = z.getmembers()
                self.assertEqual([m.name for m in members], names)
                for m in members:
                    self.assertTrue(m.isfile())
                    with z.extractfile(m) as fh:
                        self.assertEqual(sha256(fh.read()).hexdigest(), roster[m.name])
