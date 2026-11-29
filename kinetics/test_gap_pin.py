"""Synthetic admission regression; not a physical calculation."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import early_pole_native_d8_complete_upper_union as m


def fixture():
    n=2.5e-9
    e=m.EXPECTED
    levels=(2,4,8)
    low=dict(contiguous_union=e[:2],fixed_occupation=n,levels=[dict(level=k,contiguous_3to10_net_boxes=[["1","1"]]*(1 if k==2 else 3)) for k in levels])
    old=dict(aperture=e[1:3],charts=[dict(level=k,held_occupation=n,weighted_held_per_moment=[dict(observed_held_net=["1","1"])]*3) for k in (2,4)])
    new=dict(q=e[1:3],n=n,exact_native_panel_ids=list(range(149,157)),weighted_and_raw_max_observed_paired_drifts=[1e-6,1e-6],node_file_sha256=[{str(i):"a"*64 for i in range(c)} for c in (32,64)],held_weighted_observed_net_bound_by_moment=[dict(exact_observed_bounds=["1","1"]) for _ in range(3)])
    top=dict(held_n=n,paths=[dict(level=k,q=e[2:],observed_moments=[dict(summed_exact_rational_bounds=["1","1"])]*3) for k in levels])
    return low,old,new,top


class GapAdmission(unittest.TestCase):
    def test_changed_new_gap_cannot_be_admitted(self):
        with tempfile.TemporaryDirectory() as d:
            paths=[Path(d)/str(i) for i in range(4)]
            inputs=fixture()
            for p, obj in zip(paths, inputs):
                p.write_text(json.dumps(obj),encoding='utf-8')
            hs=[hashlib.sha256(p.read_bytes()).hexdigest() for p in paths]
            # Pin synthetic fixtures, not the real historical receipts.
            with patch.multiple(m, LOWER_JOIN_SHA=hs[0], OLDER_GAP_SHA=hs[1], NEW_GAP_SHA=hs[2], UPPER_SHA=hs[3], create=True):
                baseline=m.run(*paths)
                self.assertEqual(baseline['by_level'][2]['joined'][0]['strict_sign'],1)
                self.assertEqual(baseline['exact_input_sha256'],hs)
                inputs[2]['held_weighted_observed_net_bound_by_moment'][0]['exact_observed_bounds']=['-9','-9']
                paths[2].write_text(json.dumps(inputs[2]),encoding='utf-8')
                with self.assertRaisesRegex(ArithmeticError,'exact immutable'):
                    m.run(*paths)

if __name__=='__main__':
    unittest.main()
